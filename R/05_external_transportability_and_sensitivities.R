# Frozen prediction scores, interaction, robustness and population profiles
p_wald <- function(b, se) 2 * pnorm(-abs(b / se))

# Paired empirical placement values, with half credit for tied scores.
placement <- function(y, z) {
  a <- z[y == 1]; b <- z[y == 0]
  mid <- function(u,v) {
    v <- sort(v)
    (findInterval(u,v) + findInterval(u,v,left.open = TRUE)) / (2 * length(v))
  }
  list(cases = mid(a,b), controls = 1-mid(b,a))
}

rank_comparison <- function(y, old, new) {
  u <- placement(y, old); v <- placement(y, new)
  two <- function(x,y) sqrt(var(x)/length(x) + var(y)/length(y))
  measure <- function(tag, val, se, null=0, limits=c(-Inf,Inf)) {
    out <- list(val, se, max(limits[1], val-1.96*se), min(limits[2], val+1.96*se),
                p_wald(val-null,se))
    setNames(out,paste0(tag,c("", "_se","_lo","_hi","_p")))
  }
  gain <- function(x, tag) {
    a <- x[y == 1]; b <- x[y == 0]
    measure(tag, mean(a)-mean(b), two(a,b))
  }
  c(measure("clinical_auc",mean(u$cases),two(u$cases,u$controls),0.5,0:1),
    measure("auc",mean(v$cases),two(v$cases,v$controls),0.5,0:1),
    measure("delta_auc",mean(v$cases-u$cases),two(v$cases-u$cases,v$controls-u$controls)),
    gain(sign(new-old),"cnri"), gain(new-old,"idi"))
}

recalibrate <- function(y, lp) {
  a <- glm(y ~ 1 + offset(lp),family=binomial())
  b <- glm(y ~ lp,family=binomial())
  data.frame(Frozen=lp,Intercept=lp+unname(coef(a)[1]),Platt=unname(predict(b)))
}
calibration_stats <- function(y, lp) {
  a <- glm(y ~ 1 + offset(lp),family=binomial())
  b <- glm(y ~ lp,family=binomial())
  p <- plogis(lp)
  term <- function(f,i,tag,tgt) {
    val <- unname(coef(f)[i]); se <- sqrt(vcov(f)[i,i])
    setNames(list(val,se,val-1.96*se,val+1.96*se,p_wald(val-tgt,se)),
             paste0(tag,c("","_se","_lo","_hi","_p")))
  }
  err <- (y-p)^2
  c(term(a,1,"citl",0), term(b,1,"intercept",0), term(b,2,"slope",1),
    list(brier=mean(err), brier_se=sd(err)/sqrt(length(err)), oe=mean(y)/mean(p)))
}

# The clinical score used for new comparisons contains all six covariates.
# Keep the shorter historical score in the paired recalibration analyses.
prediction_terms <- function() {
  clinical <- paste(adjust,collapse=" + ")
  bmi <- paste(clinical,"+ splines::ns(bmi, df = 3)")
  c(Clinical=clinical, Clinical_BMI=bmi, Clinical_BMI_Grip=paste(bmi,"+ grip_age_inv_sd"),
    Clinical_MAU=paste(clinical,"+ ph + rhgs_inv_sd"))
}
external_benchmark <- function(base, y, eta, dev, p8_cox) {
  prob <- lapply(eta,plogis)
  auc <- function(x) mean(placement(y,x)$cases)
  grip <- rank_comparison(y,prob$Clinical_BMI,prob$Clinical_BMI_Grip)
  rel <- rank_comparison(y,prob$Clinical_BMI,prob$Clinical_BMI_RHGS)
  keys <- unlist(lapply(c("delta_auc","cnri"),function(k)
    paste0(k,c("","_se","_lo","_hi","_p"))))
  rhgs <- rel[keys]
  names(rhgs) <- sub("^(delta_auc|cnri)","\\1_rhgs",names(rhgs))
  B <- splines::ns(dev$bmi,df=3)
  cal_slope <- function(p) {
    eps <- 1e-12
    lp_p <- qlogis(pmin(pmax(p, eps), 1 - eps))
    unname(coef(glm(y ~ lp_p, family = binomial()))[2])
  }
  cbind(base,data.table(stage="Frozen",auc_clinical=auc(prob$Clinical_6),
    auc_clin_bmi=grip$clinical_auc,auc_clin_bmi_grip=grip$auc,
    auc_clin_bmi_rhgs=rel$auc,auc_clin_mau=auc(prob$Clinical_MAU),
    oe_cum_logit_bmi_grip=mean(y)/mean(prob$Clinical_BMI_Grip),
    oe_cum_logit_mau=mean(y)/mean(prob$Clinical_MAU),
    auc_8yr_cox_clinical=auc(p8_cox$Clinical_6),
    auc_8yr_cox_bmi=auc(p8_cox$Clinical_BMI),
    auc_8yr_cox_bmi_grip=auc(p8_cox$Clinical_BMI_Grip),
    auc_8yr_cox_mau=auc(p8_cox$Clinical_MAU),
    oe_8yr_cox_bmi_grip=mean(y)/mean(p8_cox$Clinical_BMI_Grip),
    oe_8yr_cox_mau=mean(y)/mean(p8_cox$Clinical_MAU),
    slope_8yr_cox_bmi_grip=cal_slope(p8_cox$Clinical_BMI_Grip),
    slope_8yr_cox_mau=cal_slope(p8_cox$Clinical_MAU),
    bmi_min=attr(B,"Boundary.knots")[1],bmi_knot1=attr(B,"knots")[1],
    bmi_knot2=attr(B,"knots")[2],bmi_max=attr(B,"Boundary.knots")[2]),
    as.data.table(c(grip[keys],rhgs)))
}
transport <- function(d, ext) {
  form <- c(Clinical="age + sex + educ_level + smoke + htn",
            Extended="age + sex + educ_level + smoke + htn + rhgs_inv_sd + ph")
  scores <- metrics <- curves <- calibration <- benchmark <- list()
  x <- rbindlist(list(d,ext),fill=TRUE)
  x[, ":="(smoke=as.numeric(smoke_now=="1_CurrentSmoker"),
           htn=as.numeric(hypertension=="1_Yes"), missing_pair=as.numeric(cohort=="NHANES"))]
  # Fit fixed 8-year stratified Cox discovery models matching internal LOCO
  cox8_terms <- prediction_terms()
  names(cox8_terms)[1] <- "Clinical_6"
  sizes_d <- table(d$cohort)
  cox8_fits <- lapply(cox8_terms, function(rhs) {
    fit <- coxph(as.formula(paste("Surv(time_cmm,event_cmm) ~", rhs, "+ strata(cohort)")),
                 data=d, ties="efron", model=TRUE)
    bh <- as.data.table(basehaz(fit, centered=TRUE))
    bh[, study := sub("^cohort=", "", as.character(strata))]
    H <- bh[!(time > 8), .(hazard8 = last(hazard)), by = study]
    list(fit = fit, h8 = weighted.mean(H$hazard8, as.numeric(sizes_d[H$study])))
  })
  # Missing design stratum for NHANES. Its intercept absorbs both unknown
  # binary predictors, whose slopes are identified by KNHANES in the anchor.
  for (src in c("Prospective","Anchor")) for (out in c("CMM","CMD")) {
    outcome <- if(out=="CMM") "cmm_prev" else "cmd_any_prev"
    if (src=="Prospective") {
      dev <- x[!is.na(event_cmm)]
      dev[, y := if(out=="CMM") event_cmm else event_any_cmd]
    } else {
      dev <- x[cohort %in% c("NHANES","KNHANES") & !is.na(get(outcome))]
      dev[,y:=get(outcome)]
    }
    models <- form
    compare_bmi <- src=="Prospective" && out=="CMM"
    if (compare_bmi) {
      extra <- prediction_terms()
      names(extra)[1] <- "Clinical_6"
      models <- c(models,extra,Clinical_BMI_RHGS=paste(extra[["Clinical_BMI"]],"+ rhgs_inv_sd"))
    }
    fits <- lapply(models, function(f) {
      if (src=="Anchor") f <- paste(f,"+ missing_pair")
      glm(as.formula(paste("y ~",f)), family=binomial(), data=dev)
    })
    for (k in names(fits)) {
      mod <- fits[[k]]
      co <- coef(summary(mod))
      stopifnot(mod$converged,all(is.finite(coef(mod))))
      scores[[length(scores)+1]] <- data.table(source=src,outcome=out,score=k,n=nrow(dev),
        events=sum(dev$y),term=rownames(co),beta=co[,1],se=co[,2],p=co[,4],
        lo=co[,1]-1.96*co[,2],hi=co[,1]+1.96*co[,2])
    }
    for (target in c("LASI","CRELES")) {
      z <- x[cohort==target & !is.na(get(outcome))]
      y <- z[[outcome]]
      eta <- lapply(fits,function(f) unname(predict(f,newdata=z)))
      lp <- lapply(eta[names(form)],function(v) recalibrate(y,v))
      base <- data.table(source=src,outcome=out,cohort=target,total=sum(x$cohort==target),
                         n=nrow(z), events=sum(y))
      if (compare_bmi) {
        p8_cox <- lapply(cox8_fits, function(cf) {
          lp_c <- predict(cf$fit, newdata=z, type="lp", reference="sample")
          unname(-expm1(-cf$h8 * exp(lp_c)))
        })
        benchmark[[target]] <- external_benchmark(base,y,eta,dev,p8_cox)
      }
      for (stage in names(lp$Extended)) {
        v <- lp$Extended[[stage]]; u <- lp$Clinical[[stage]]
        p <- plogis(v)
        metrics[[length(metrics)+1]] <- cbind(base,stage=stage,
          as.data.table(c(rank_comparison(y,plogis(u),p),calibration_stats(y,v),
                          list(clinical_brier=mean((y-plogis(u))^2)))))
        cuts <- pmin(10L,ceiling(frank(p,ties.method="average")*10/length(y)))
        cal <- data.table(y,p,cuts)[,.(n=.N,predicted=mean(p),observed=mean(y)),by=cuts][order(cuts)]
        calibration[[length(calibration)+1]] <- cbind(base[,.(source,outcome,cohort)],stage=stage,cal)
      }
      for (k in names(eta)) {
        s <- eta[[k]]
        roc <- data.table(y,s)[,.(tp=sum(y),fp=sum(1-y)),by=s][order(-s)]
        ix <- unique(round(seq(1,nrow(roc),length.out=251)))
        curves[[length(curves)+1]] <- cbind(base[,.(source,outcome,cohort)],score=k,
          data.table(fpr=c(0,cumsum(roc$fp)[ix]/sum(1-y)),tpr=c(0,cumsum(roc$tp)[ix]/sum(y))))
      }
    }
  }
  list(frozen_coefficients=rbindlist(scores), transport=rbindlist(metrics),bmi_benchmark=rbindlist(benchmark),
       calibration=rbindlist(calibration), roc=rbindlist(curves))
}

adjust <- c("age","sex","educ_level","married","smoke_now","hypertension")
model3 <- function(x, exposure="ph", add=NULL) {
  v <- adjust[vapply(x[,..adjust],uniqueN,0L)>1]
  if (uniqueN(x$cohort)>1L) v <- c(v,"strata(cohort)")
  coxph(reformulate(c(exposure,v,add),"Surv(time_cmm,event_cmm)"),data=x,ties="efron")
}
effect <- function(fit, tag, term="ph3") {
  b <- unname(coef(fit)[term]); se <- sqrt(vcov(fit)[term,term])
  data.table(label=tag,n=fit$n,events=fit$nevent,beta=b,se=se,hr=exp(b),
             lo=exp(b-1.96*se),hi=exp(b+1.96*se),p=p_wald(b,se))
}
pool_re <- function(tab, label) {
  fit <- metafor::rma.uni(yi=tab$beta,sei=tab$se,method="REML",test="knha")
  pi <- predict(fit, transf=exp)
  data.table(label=label,n=sum(tab$n),events=sum(tab$events),beta=as.numeric(coef(fit)),
             se=fit$se,hr=pi$pred,lo=pi$ci.lb,hi=pi$ci.ub,p=fit$pval,
             pi_lo=pi$pi.lb,pi_hi=pi$pi.ub,i2=fit$I2,tau2=fit$tau2,Q=fit$QE,Q_p=fit$QEp)
}
interaction_indices <- function(fit) {
  keys <- c("ph1","ph2","ph3")
  h <- exp(unname(coef(fit)[keys])); V <- vcov(fit)[keys,keys]
  r <- h[3]-h[2]-h[1]+1
  g <- h*c(-1,-1,1); den <- h[1]+h[2]-2
  si <- (h[3]-1)/den
  # SI is evaluated on the log scale when positive.
  row <- function(name,value,grad,log=FALSE) {
    se <- sqrt(drop(grad%*%V%*%grad))
    inv <- if(log) exp else identity
    data.table(index=name,estimate=inv(value),se=se,lo=inv(value-1.96*se),
               hi=inv(value+1.96*se),p=p_wald(value,se),scale=if(log)"log" else "identity")
  }
  rbind(row("RERI",r,g),row("AP",r/h[3],(g-c(0,0,r))/h[3]),
        row("SI",log(si),h*c(-1/den,-1/den,1/(h[3]-1)),TRUE),
        row("Multiplicative",log(h[3]/prod(h[1:2])),c(-1,-1,1),TRUE))
}
competing <- function(d) {
  m <- d[death_linkage==1]
  stopifnot(nrow(m)==87301L)
  m[, status:=factor(competing_cmm_status,0:2,c("censored","CMM","death"))]
  z <- rbindlist(lapply(split(m,m$cohort),function(s)
    finegray(Surv(time_cmm_comp,status) ~ ph+age+sex+educ_level+married+smoke_now+
               hypertension+cohort+person_id, data=s,etype="CMM")))
  f <- coxph(Surv(fgstart,fgstop,fgstatus) ~ ph+age+sex+educ_level+married+
               smoke_now+hypertension+strata(cohort),data=z,weights=fgwt,cluster=person_id,
             ties="breslow")
  effect(f,"Fine-Gray")[,n:=nrow(m)]
}
subgroup_models <- function(d) {
  ans <- list()
  for (key in c("age_group","sex","educ_level","smoke_now","hypertension","region")) {
    d[, subgroup:=factor(get(key))]
    nuisance <- if (key=="age_group") "subgroup" else NULL
    a <- model3(d,add=nuisance)
    # Nonreference interaction contrasts avoid aliased region and stratum intercepts.
    m <- model.matrix(~ph*subgroup, data=d)
    m <- m[,grepl(":",colnames(m)),drop=FALSE]
    colnames(m) <- paste0("cross",seq_len(ncol(m)))
    b <- model3(cbind(d,as.data.table(m)),add=c(nuisance,colnames(m)))
    df <- sum(is.finite(coef(b)))-sum(is.finite(coef(a)))
    test <- pchisq(2*(b$loglik[2]-a$loglik[2]),df,lower.tail=FALSE)
    for (s in levels(d$subgroup)) ans[[length(ans)+1]] <-
      effect(model3(d[subgroup==s]),s)[, ":="(variable=key,interaction_p=test,interaction_df=df)]
  }
  d[,subgroup:=NULL]
  rbindlist(ans)
}
# Natural spline restricted to be linear outside the two boundary knots.
dose_curve <- function(d,key) {
  conditional <- key=="grip_adj_bmi"
  term <- if (conditional) "grip_age_inv_sd" else key
  add <- if (conditional) "splines::ns(bmi, df = 3)" else NULL
  x <- d[[term]]
  qs <- quantile(x,c(.05,.35,.65,.95))
  B <- splines::ns(x,knots=qs[2:3],Boundary.knots=qs[c(1,4)])
  k <- paste0("basis",1:3)
  z <- copy(d)
  z[,(k):=as.data.table(B)]
  f <- model3(z,k,add); f0 <- model3(z,NULL,add); f1 <- model3(z,term,add)
  lrt <- function(a,df) pchisq(2*(f$loglik[2]-a$loglik[2]),df,lower.tail=FALSE)
  xx <- seq(quantile(x,.005),quantile(x,.995),length.out=181)
  ref <- median(x)
  delta <- sweep(predict(B,xx),2,predict(B,ref),"-")
  mu <- drop(delta%*%coef(f)[k])
  se <- sqrt(rowSums((delta%*%vcov(f)[k,k])*delta))
  h <- hist(x,breaks=seq(min(x),max(x),length.out=81),plot=FALSE)
  list(stats=data.table(exposure=key,n=f$n,events=f$nevent,reference=ref,
          knot1=qs[1],knot2=qs[2],knot3=qs[3],knot4=qs[4],
          aic=AIC(f),aic_linear=AIC(f1),p=lrt(f0,3),nonlinear=lrt(f1,2)),
       curve=data.table(exposure=key,x=xx,hr=exp(mu),lo=exp(mu-1.96*se),hi=exp(mu+1.96*se)),
       density=data.table(exposure=key,x=h$mids,density=h$density))
}
primary_tests <- function(d,primary) {
  # Scores 0 to 3 indicate Q4 to Q1. A tied measurement stays in one quartile.
  d[,q_deficit:=4L-cut(rhgs,c(-Inf,quantile(rhgs,c(.25,.50,.75)),Inf),
                         labels=FALSE),by=.(cohort,sex)]
  vars <- list(character(),c("age","sex"),adjust)
  keys <- paste0("ph",1:3)
  ans <- rbindlist(lapply(seq_along(vars),function(k) {
    cox <- function(term) {
      f <- reformulate(c(term,vars[[k]],"strata(cohort)"),"Surv(time_cmm,event_cmm)")
      coxph(f,data=d,ties="efron")
    }
    a <- if (k==3L) primary else cox("ph")
    null <- cox(NULL)
    q <- cox("q_deficit")
    stopifnot(a$n==nrow(d),null$n==a$n,q$n==a$n)
    b <- coef(a)[keys]
    w <- drop(crossprod(b,solve(vcov(a)[keys,keys],b)))
    lr <- 2*(tail(a$loglik,1)-tail(null$loglik,1))
    beta <- unname(coef(q)["q_deficit"])
    se <- sqrt(vcov(q)["q_deficit","q_deficit"])
    data.table(model=k,n=a$n,events=a$nevent,df=3L,wald_chisq=w,
      wald_p=pchisq(w,3,lower.tail=FALSE),lrt_chisq=lr,lrt_p=pchisq(lr,3,lower.tail=FALSE),
      trend_df=1L,trend_beta=beta,trend_se=se,trend_hr=exp(beta),
      trend_lo=exp(beta-1.96*se),trend_hi=exp(beta+1.96*se),trend_p=p_wald(beta,se))
  }))
  d[,q_deficit:=NULL]
  ans
}
incidence <- function(d,fit) {
  tt <- seq(0,12,.5)
  raw <- summary(survfit(Surv(time_cmm,event_cmm)~ph,data=d,conf.type="log-log"),
                 times=tt,extend=TRUE)
  result <- data.table(level=sub("ph=","",raw$strata),year=raw$time,risk=1-raw$surv,
                       lo=1-raw$upper,hi=1-raw$lower,at_risk=raw$n.risk)
  # The transformed interval is undefined before the first event.
  result[risk==0,":="(lo=0,hi=0)]
  stopifnot(!anyNA(result))
  bh <- as.data.table(basehaz(fit,centered=FALSE))
  horizon <- min(d[,max(time_cmm),cohort]$V1)
  lp <- predict(fit,type="lp",reference="zero")
  b <- c("0"=0,setNames(coef(fit)[paste0("ph",1:3)],1:3))
  d[,risk0:=exp(lp-b[as.character(ph)])]
  adjusted <- rbindlist(lapply(0:3,function(j) {
    groups <- lapply(unique(d$cohort), function(g) {
      h <- bh[as.character(strata)==g | as.character(strata)==paste0("cohort=",g)]
      stopifnot(nrow(h)>0)
      H <- c(0,h$hazard)[1+findInterval(tt,h$time)]
      r <- d[cohort==g,risk0]*exp(b[as.character(j)])
      vapply(H,function(a)sum(-expm1(-a*r)),0.0)
    })
    data.table(level=as.character(j),year=tt,risk=Reduce("+",groups)/nrow(d),
               common_support=as.integer(!(tt>horizon)))
  }))
  d[,risk0:=NULL]
  fixed <- fixed_time_risks(d,adjusted,bh,lp,horizon)
  list(km=result,adjusted=adjusted,fixed_time_risks=fixed)
}

# Group curves standardize to the same population. The overall row predicts
# under each participant's actual phenotype with their own cohort's hazard.
fixed_time_risks <- function(d,adjusted,bh,lp,horizon) {
  m <- d[death_linkage==1]
  stopifnot(nrow(m)==87301L)
  m[,status:=factor(competing_cmm_status,0:2,c("cens","cmm","death"))]
  tt <- c(8,12)
  by_ph <- summary(survfit(Surv(time_cmm_comp,status)~ph,data=m),times=tt)
  all_ph <- summary(survfit(Surv(time_cmm_comp,status)~1,data=m),times=tt)
  overall <- Reduce("+",lapply(unique(d$cohort),function(g) {
    h <- bh[as.character(strata) %in% c(g,paste0("cohort=",g))]
    H <- c(0,h$hazard)[1+findInterval(tt,h$time)]
    rr <- exp(lp[d$cohort==g])
    vapply(H,function(a) sum(-expm1(-a*rr)),0.0)
  }))/nrow(d)
  rbindlist(lapply(c("Overall",levels(d$ph)),function(k) {
    all_levels <- k=="Overall"
    x <- if (all_levels) d else d[ph==k]
    y <- if (all_levels) m else m[ph==k]
    survival_curve <- summary(survfit(Surv(time_cmm,event_cmm)~1,data=x,conf.type="log-log"),times=tt)
    marginal <- if (all_levels) overall else adjusted[level==k & year %in% tt,risk]
    aj <- if (all_levels) all_ph else by_ph
    rows <- if (all_levels) seq_along(tt) else which(aj$strata==paste0("ph=",k))
    stopifnot(all(aj$time[rows]==tt),length(marginal)==2L,all(survival_curve$time==tt))
    out <- data.table(level=k,n=nrow(x),events=sum(x$event_cmm),
                      crude_proportion_pct=100*mean(x$event_cmm),
                      cif_n=nrow(y),cif_events=sum(y$status=="cmm"))
    for (i in seq_along(tt)) {
      name <- paste0(tt[i],"yr")
      cols <- c(paste0("km_",name,c("_pct","_lo","_hi","_at_risk")),
                paste0("marginal_cox_",name,c("_pct","_common_support")),
                paste0("cif_",name,c("_pct","_lo","_hi")))
      out[,(cols):=list(100*(1-survival_curve$surv[i]),100*(1-survival_curve$upper[i]),100*(1-survival_curve$lower[i]),
                        survival_curve$n.risk[i],100*marginal[i],as.integer(!(tt[i]>horizon)),
                        100*aj$pstate[rows[i],"cmm"],100*aj$lower[rows[i],"cmm"],
                        100*aj$upper[rows[i],"cmm"])]
    }
    out
  }))
}
# A negative test at year 8 counts as observed. Use inverse censoring survival
# immediately before the event time or horizon, separately in each test cohort.
censor_weights <- function(time,event,horizon=8) {
  z <- survfit(Surv(time,1L-event)~1)
  G <- c(1,z$surv)[1L+findInterval(pmin(time,horizon),z$time,left.open=TRUE)]
  stopifnot(all(G>0),all(is.finite(G)))
  1/G
}
ipcw_auc <- function(score,w,case,control) {
  # Weighted empirical placement. Tied predictions receive half credit.
  o <- order(score[control])
  x <- score[control][o]
  s <- c(0,cumsum(w[control][o]))
  low <- s[1L+findInterval(score[case],x,left.open=TRUE)]
  high <- s[1L+findInterval(score[case],x)]
  weighted.mean((low+high)/(2*tail(s,1)),w[case])
}

validate_fold <- function(x,g) {
  models <- names(prediction_terms())
  n <- length(models)
  case <- x$event_cmm==1L & !(x$time_cmm>8)
  control <- !case & !(x$time_cmm<8)
  stopifnot(any(case),any(control),all(is.finite(as.matrix(x[,..models]))))
  obs <- 1-summary(survfit(Surv(time_cmm,event_cmm)~1,data=x),times=8)$surv
  expected <- colMeans(x[,..models])
  auc <- vapply(models,function(v) ipcw_auc(x[[v]],x$w,case,control),0.0)
  # Joint infinitesimal jackknife for the four scores on identical participants.
  # Report full follow-up Harrell C and the restricted eight-year counterpart.
  f <- reformulate(models,"Surv(time_cmm,event_cmm)")
  compare <- c(NA_integer_,1L,2L,1L)
  paired <- function(cc,suffix) {
    cstat <- unname(cc$concordance)
    stopifnot(identical(names(cc$concordance),models))
    se <- sqrt(diag(cc$var))
    delta <- cstat-cstat[compare]
    diff_se <- sqrt(se^2+se[compare]^2-2*cc$var[cbind(seq_len(n),compare)])
    data <- data.table(c_index=cstat,c_se=se,delta_c=delta,delta_c_se=diff_se,
                       delta_c_p=p_wald(delta,diff_se))
    setnames(data,paste0(names(data),suffix))
    data
  }
  cbind(data.table(cohort=g,model=models,comparator=c("Reference",models[compare[-1]]),
          n=nrow(x),events=sum(x$event_cmm),cases8=sum(case),controls8=sum(control),
          auc_8yr=auc,delta_auc_8yr=auc-auc[compare],km_8yr=obs,
          predicted_8yr=expected,oe_8yr=obs/expected),
        paired(concordance(f,data=x,reverse=TRUE),""),
        paired(concordance(f,data=x,reverse=TRUE,ymax=8),"_8yr"))
}
prospective_loco_pred <- function(d) {
  terms <- prediction_terms()
  out <- lapply(sort(unique(d$cohort)),function(g) {
    cat(timestamp(),"Held out",g,"\n")
    train <- d[cohort!=g]
    test <- d[cohort==g]
    sizes <- table(train$cohort)
    pred <- test[,.(cohort,time_cmm,event_cmm,w=censor_weights(time_cmm,event_cmm))]
    for (k in names(terms)) {
      form <- as.formula(paste("Surv(time_cmm,event_cmm) ~",terms[[k]],"+ strata(cohort)"))
      fit <- coxph(form,data=train,ties="efron",model=TRUE)
      stopifnot(fit$n==nrow(train),all(is.finite(coef(fit))))
      # Match the centering of the score and cumulative baseline hazards.
      # Sample-size weights and spline knots are estimated without test data.
      bh <- as.data.table(basehaz(fit,centered=TRUE))
      bh[,study:=sub("^cohort=","",as.character(strata))]
      H <- bh[!(time>8),.(hazard8=last(hazard)),by=study]
      stopifnot(setequal(H$study,names(sizes)),all(!(bh[,max(time),by=study]$V1<8)))
      h8 <- weighted.mean(H$hazard8,as.numeric(sizes[H$study]))
      lp <- predict(fit,newdata=test,type="lp",reference="sample")
      pred[,(k):=-expm1(-h8*exp(lp))]
    }
    pred
  })
  all <- rbindlist(out)
  stopifnot(nrow(all)==nrow(d))
  rbind(rbindlist(lapply(out,function(z) validate_fold(z,first(z$cohort)))),
        validate_fold(all,"Overall"))
}
population <- function(d,ext) {
  x <- rbindlist(list(d,ext),fill=TRUE)
  stopifnot(nrow(x)==181570, uniqueN(x$country_iso3)==35)
  x[,design:=ifelse(is.na(event_cmm),"Survey","Prospective")]
  pop <- x[,.(n=.N),by=.(design,region,cohort,ph)][,total:=sum(n),by=cohort][,share:=n/total]
  f <- glm(mau_severe_binary~country_iso3+splines::ns(age,df=4)+sex,family=binomial(),data=x)
  z <- x[,.(weight=.N/nrow(x)),by=.(age,sex)]
  profiles <- x[,.(n=.N,crude=mean(mau_severe_binary),
                   assessable=sum(!is.na(cmm_prev))+sum(!is.na(event_cmm)),
                   events=sum(cmm_prev,event_cmm,na.rm=TRUE),py=sum(time_cmm,na.rm=TRUE)),
                by=.(country_iso3,design)]
  profiles[,burden:=ifelse(py>0,1000*events/py,100*events/assessable)]
  profiles[,standardized:=sum(z$weight*predict(f,newdata=transform(z,country_iso3=.BY[[1]]),
                                              type="response")),by=country_iso3]
  list(architecture=pop,countries=profiles)
}
evalue <- function(z) z+sqrt(z*(z-1))
evidence <- function(name,measure,b,l,h,common=FALSE) {
  rr <- max(b,1/b)
  closest <- max(1,l,1/h)
  # For a nonrare outcome, use a hazard-specific conversion for HR and
  # a square-root approximation for OR. Retain both assumptions for inspection.
  nonrare <- if(measure=="HR") function(z) expm1(log(.5)*sqrt(z))/expm1(log(.5)/sqrt(z)) else sqrt
  conv <- if(common) nonrare else identity
  data.table(model=name,measure=measure,estimate=b,lo=l,hi=h,point=evalue(conv(rr)),
             limit=evalue(conv(closest)),conversion=if(!common)"Rare outcome" else paste("Common",measure),
             rare_point=evalue(rr),rare_limit=evalue(closest),
             common_point=evalue(nonrare(rr)),common_limit=evalue(nonrare(closest)))
}
run_transport <- function() {
  cat(timestamp(),"Prospective and cross-sectional scores\n")
  d <- get_dt("POOLED_7COHORTS_LONG_S0.csv")
  ext <- rbindlist(lapply(paste0(c("NHANES","KNHANES","LASI","CRELES"),"_clean.csv"),get_dt),fill=TRUE)
  for (x in list(d,ext)) {
    x[,ph:=factor(2*low_muscle+high_adiposity,levels=0:3)]
    x[,grip_age_inv_sd:=-as.numeric(scale(resid(lm(grip_kg~age)))),by=.(cohort,sex)]
    stopifnot(all(is.finite(x$grip_age_inv_sd)))
  }
  stopifnot(nrow(d)==106330L,sum(d$event_cmm)==3786L)
  prediction <- transport(d,ext)
  cv <- prospective_loco_pred(d)
  pop <- population(d,ext)
  cat(timestamp(),"Cox models, interaction and heterogeneity\n")
  primary <- model3(d)
  tests <- primary_tests(d,primary)
  joint <- rbindlist(lapply(1:3,function(j) effect(primary,as.character(j),paste0("ph",j))))
  abc <- interaction_indices(primary)
  studies <- rbindlist(lapply(sort(unique(d$cohort)),function(g) effect(model3(d[cohort==g]),g)))
  pooled <- pool_re(studies,"REML")
  # Pairwise 2-group extreme-phenotype subcohort synthesis (Robust/Normoadipose vs Dynapenic/HighAdiposity; n = 45,889)
  d_pair <- copy(d[ph %in% c("0","3")])
  d_pair[, ph_pair := as.integer(ph == "3")]
  cohort_pairwise <- rbindlist(lapply(sort(unique(d_pair$cohort)), function(g)
    effect(model3(d_pair[cohort == g], "ph_pair"), g, "ph_pair")))
  pairwise_meta <- pool_re(cohort_pairwise, "Pairwise_2Group_REML")
  # Sensitivity to the middle education category with zero events in MHAS.
  mx <- copy(d[cohort=="MHAS"])
  mx[,educ_level:=ifelse(educ_level=="0_Low","Low","Other")]
  collapsed <- effect(model3(mx),"MHAS")
  alternate <- pool_re(rbind(studies[label!="MHAS"],collapsed),"Combined upper education levels in MHAS")
  loco <- rbindlist(lapply(studies$label,function(g) effect(model3(d[cohort!=g]),g)))
  meta <- rbindlist(lapply(studies$label,function(g) pool_re(studies[label!=g],g)))
  lag <- effect(model3(d[!(time_cmm<2)]),"2-year lag")
  cc <- effect(model3(d[complete_covar_flag==1]),"Complete covariates")
  clin <- effect(model3(d,"mau_pheno4_clin"),"Clinical","mau_pheno4_clin3_Dynapenic_HighAdiposity")
  d[,uniform:=factor(2*(grip_kg<ifelse(sex=="1_Male",27,16))+high_adiposity)]
  uniform <- effect(model3(d,"uniform"),"EWGSOP2","uniform3")
  w <- d[!is.na(whtr) & !is.na(bri)]
  w[,central:=factor(2*low_muscle+(!(whtr<.50)))]
  w[,bri_deficit:=-as.numeric(scale(resid(lm(grip_kg~age+bri)))),by=.(cohort,sex)]
  bri_cut <- 364.2-365.5*sqrt(1-(.50/pi)^2)
  w[,central_bri:=factor(2*low_muscle+(!(bri<bri_cut)))]
  stopifnot(identical(w$central,w$central_bri))
  bri_model <- effect(model3(w,"central_bri"),"BRI equivalent of WHtR 0.50","central_bri3")
  bri_model[,threshold:=bri_cut]
  waist <- effect(model3(w,"central"),"WHtR 0.50","central3")
  waist55 <- effect(model3(w,"mau_pheno4_whtr"),"WHtR 0.55","mau_pheno4_whtr3_Dynapenic_HighAdiposity")
  continuous <- rbindlist(lapply(c("mau_whtr_deficit_sd","bri_deficit"),function(v)
    effect(model3(w,v),v,v)))
  fg <- competing(d)
  sensitivity <- rbind(effect(primary,"Model 3"),fg,lag,clin,uniform,waist,waist55,cc)
  cox_diag <- cox_audit_diagnostics(d,ext,primary)
  cat(timestamp(),"Subgroup interactions and splines\n")
  subgroups <- subgroup_models(d)
  spl <- lapply(c("rhgs","mau_deficit_sd","grip_adj_bmi"),function(v) dose_curve(d,v))
  inc <- incidence(d,primary)
  ex <- rbindlist(lapply(split(ext,ext$cohort),function(s) {
    cov <- adjust[vapply(s[,..adjust],uniqueN,0L)>1]
    fit <- glm(reformulate(c("ph",cov),"cmm_prev"),data=s,family=binomial())
    co <- coef(summary(fit))["ph3",]
    data.table(cohort=first(s$cohort),n=nobs(fit),events=sum(fit$y),beta=co[1],se=co[2],
               odds=exp(co[1]),lo=exp(co[1]-1.96*co[2]),hi=exp(co[1]+1.96*co[2]),p=co[4])
  }))
  ext_extra <- build_external_extra(ext)
  t1_full <- build_baseline_table1(d, inc$fixed_time_risks)
  t2_full <- build_table2_models(d, primary, tests, studies, pooled, cohort_pairwise, pairwise_meta)
  ev <- rbind(evidence("Pooled Cox","HR",sensitivity$hr[1],sensitivity$lo[1],sensitivity$hi[1]),
              evidence("REML","HR",pooled$hr,pooled$lo,pooled$hi),
              rbindlist(lapply(seq_len(nrow(ex)),function(i) with(ex[i],
                evidence(cohort,"OR",odds,lo,hi,!(events/n<.10))))))
  c(list(methods=list(
    prospective="Cox Efron ties, stratified by cohort. Phenotype + age + sex + education + marital status + smoking + hypertension. Level 0 reference.",
    tests="Models 1 to 3 use cohort strata with no additional adjustment, age and sex, then all six covariates. Global Wald and likelihood-ratio tests use three phenotype indicators. The separate RHGS trend scores cohort-sex quartiles Q4 to Q1 as 0 to 3.",
    missingness="Among eligible participants, age, sex, BMI and grip are required for inclusion. Original categorical fields retain unknown and structurally unavailable responses before filling. Counts include both and are reconciled with the individual complete-case flag.",
    standardization="Grip deficit is the negative standardized residual from grip regressed on age in each cohort-sex group. Baseline predictors are standardized without outcomes. The conditional four-knot curve also includes a 3-df natural spline for BMI.",
    benchmark="Clinical_6 uses six clinical covariates, Clinical_BMI adds a 3-df BMI spline, and Clinical_MAU adds phenotype and inverse RHGS to Clinical_6. Prospective logistic coefficients and knots are fixed before survey scoring. Historical Clinical and Extended scores omit marital status.",
    prediction="Each test cohort is excluded from Cox fitting. Mean training cumulative baseline hazard at year 8 uses training cohort sizes as weights. Pooled performance uses all out-of-fold predictions. O/E divides Kaplan-Meier risk by average predicted risk.",
    concordance="Harrell C over follow-up and separately through year 8. Paired infinitesimal jackknife inference is conditional on fitted scores. No contrast is defined for the reference model.",
    discrimination="Cumulative-dynamic IPCW AUC at year 8. Cases diagnosed by 8, controls event-free and followed to at least 8. Inverse reverse-KM censoring survival immediately before diagnosis or year 8 within each held-out cohort. Ties receive half credit.",
    fixed_time="Kaplan-Meier complement with log-log intervals and model-standardized Cox risks in seven cohorts. Group predictions standardize over all participants, overall predictions retain observed phenotypes. Aalen-Johansen estimates use five mortality-linked cohorts only.",
    combined="REML with Hartung-Knapp inference. Prediction interval uses the fitted random-effects distribution.",
    interaction="Hazard ratio scale. Delta intervals on identity for RERI and AP and log for SI and product ratio.",
    mortality="Cohort-specific censoring weights, Fine-Gray with person-clustered variance and stratified baseline subdistribution hazards.",
    risk="Logit of any recorded incident outcome over available follow-up or separately of prevalent disease. Transport to prevalence is exploratory. Frozen coefficients include intercept.",
    anchor="Missing stratum intercept for NHANES. Smoking and hypertension effects in anchor identified by KNHANES.",
    validation="Paired DeLong inference. Conditional cNRI and IDI standard errors from independent cases and controls. Recalibration and evaluation on same external observations.",
    profiles="Country prevalence standardized to pooled age and sex via logistic natural spline (4 df). CMM reported per 1000 person-years or percent with observed survey outcomes.",
    curves="Kaplan-Meier complement and marginal Cox predictions. Beyond common support cohort baseline hazards carried at last observed value.",
    adiposity="Reconstruct WHtR ≥0.50. Provided phenotype uses ≥0.55. BRI deficit is negative standardized grip residual on age and BRI by cohort and sex.",
    evalues="Rare-outcome approximation for HR and OR if risk below 10 percent. Otherwise hazard conversion for HR and square root for OR. Both assumptions reported. CI limit nearest unity.",
    interpretation=if(abc$lo[1]>0)"Positive excess on the additive hazard ratio scale" else if(abc$hi[1]<0)"Negative excess on the additive hazard ratio scale" else "No clear departure from additivity on the hazard ratio scale"),
    primary_tests=tests,prospective_loco_pred=cv,missingness=covar_missingness(d,ext),
    sensitivity=sensitivity,cox_diagnostics=cox_diag,central_bri=bri_model,central_continuous=continuous,joint=joint,interaction=abc,
    cohort_hr=studies,meta=pooled,cohort_pairwise_hr=cohort_pairwise,pairwise_meta=pairwise_meta,
    table1=t1_full,table2_models=t2_full,external_extra=ext_extra,
    mhas_check=collapsed,meta_check=alternate,loco=loco,loco_meta=meta,subgroups=subgroups,
    spline_tests=rbindlist(lapply(spl,"[[","stats")),spline_curves=rbindlist(lapply(spl,"[[","curve")),
    densities=rbindlist(lapply(spl,"[[","density")),external_odds=ex,evalues=ev),
    inc,pop,prediction)
}

# In eligible samples age, sex, BMI and grip are required measurements. The
# four categorical source fields retain separate unknown and unavailable codes.
covar_missingness <- function(d, ext) {
  required <- c("age","sex","bmi","grip_kg")
  items <- c("educ_level","married","smoke_now","hypertension")
  fields <- c(required,paste0(items,"_raw"))
  keep <- c("cohort","complete_covar_flag",fields)
  z <- rbind(d[, ..keep],ext[, ..keep])
  z[,design:=ifelse(cohort %in% d$cohort,"Prospective","Survey")]
  flags <- lapply(z[,..fields],function(v) is.na(v) | v %in% c("9_Unknown","9_Unavailable"))
  stopifnot(all(z$complete_covar_flag == !Reduce("|",flags)),
            sum(z[design=="Prospective",complete_covar_flag])==76873L)
  flag_names <- paste0(c(required,items),"_missing_n")
  z[,(flag_names):=flags]
  z[,unavailable:=""]
  for (v in items) z[get(paste0(v,"_raw"))=="9_Unavailable",
                     unavailable:=paste0(unavailable,v," ")]
  z[,unavailable:=trimws(unavailable)]
  counts <- function(x) {
    by_group <- x[,c(list(n=.N,complete_covar_n=sum(complete_covar_flag),
                         structurally_unavailable=if (all(unavailable=="")) "None" else
                           paste(unique(unlist(strsplit(unavailable[unavailable!=""]," "))),collapse=" ")),
                     lapply(.SD,sum)),by=.(design,cohort),.SDcols=flag_names]
    by_group[,complete_covar_pct:=100*complete_covar_n/n]
    for (v in flag_names) by_group[,(sub("_n$","_pct",v)):=100*get(v)/n]
    by_group
  }
  rbind(counts(z),counts(copy(z)[,cohort:=paste0(design,"_Total")]))
}

build_external_extra <- function(ext) {
  nh_m <- ext[cohort == "NHANES" & is.finite(time_mort_yr) & time_mort_yr > 0]
  f_nh_mort <- coxph(Surv(time_mort_yr, event_cvd_mort) ~ ph + age + sex + educ_level,
                     data = nh_m, ties = "efron")
  cm <- coef(summary(f_nh_mort))["ph3", ]
  nh_p <- ext[cohort == "NHANES" & !is.na(cmm_prev)]
  f_nh_prev <- glm(cmm_prev ~ ph + age + sex + educ_level, data = nh_p, family = binomial())
  cp <- coef(summary(f_nh_prev))["ph3", ]
  kn_cmm <- ext[cohort == "KNHANES" & !is.na(cmm_prev)]
  f_kn_rhgs <- glm(cmm_prev ~ rhgs_inv_sd + age + sex + educ_level + smoke_now + hypertension,
                   data = kn_cmm, family = binomial())
  ck1 <- coef(summary(f_kn_rhgs))["rhgs_inv_sd", ]
  kn_cmd <- ext[cohort == "KNHANES" & !is.na(cmd_any_prev)]
  f_kn_cmd <- glm(cmd_any_prev ~ ph + age + sex + educ_level + smoke_now + hypertension,
                  data = kn_cmd, family = binomial())
  ck2 <- coef(summary(f_kn_cmd))["ph3", ]
  z <- qnorm(0.975)
  mk <- function(coh, out_name, exp_name, measure, n_val, ev_val, b, se, pval, adj_str) {
    data.table(cohort = coh, outcome = out_name, exposure = exp_name, measure = measure,
               n = as.integer(n_val), events = as.integer(ev_val), beta = unname(b), se = unname(se),
               estimate = unname(exp(b)), lo = unname(exp(b - z * se)), hi = unname(exp(b + z * se)),
               p = unname(pval), adjustment = adj_str)
  }
  rbind(
    mk("NHANES", "event_cvd_mort", "Dynapenic_High_vs_Robust_Normal", "HR",
       f_nh_mort$n, f_nh_mort$nevent, cm["coef"], cm["se(coef)"], cm["Pr(>|z|)"],
       "age + sex + educ_level (unweighted Cox)"),
    mk("NHANES", "cmm_prev", "Dynapenic_High_vs_Robust_Normal", "OR",
       nobs(f_nh_prev), sum(f_nh_prev$y), cp[1], cp[2], cp[4],
       "age + sex + educ_level (unweighted logistic)"),
    mk("KNHANES", "cmm_prev", "rhgs_inv_sd", "OR",
       nobs(f_kn_rhgs), sum(f_kn_rhgs$y), ck1[1], ck1[2], ck1[4],
       "age + sex + educ_level + smoke_now + hypertension (unweighted logistic)"),
    mk("KNHANES", "cmd_any_prev", "Dynapenic_High_vs_Robust_Normal", "OR",
       nobs(f_kn_cmd), sum(f_kn_cmd$y), ck2[1], ck2[2], ck2[4],
       "age + sex + educ_level + smoke_now + hypertension (unweighted logistic)")
  )
}

build_baseline_table1 <- function(d, fixed_risks) {
  lvls <- levels(d$ph)
  smd_cont <- function(v) {
    ms <- vapply(lvls, function(g) mean(v[d$ph == g]), 0.0)
    vs <- vapply(lvls, function(g) var(v[d$ph == g]), 0.0)
    pairs <- combn(seq_along(lvls), 2)
    mean(apply(pairs, 2, function(ij) abs(ms[ij[1]] - ms[ij[2]]) / sqrt((vs[ij[1]] + vs[ij[2]]) / 2)))
  }
  smd_cat <- function(v) {
    cats <- sort(unique(as.character(v)))
    stopifnot(!(length(cats) < 2L))
    if (length(cats) == 2L) {
      ps <- vapply(lvls, function(g) mean(v[d$ph == g] == cats[2]), 0.0)
      pairs <- combn(seq_along(lvls), 2)
      return(mean(apply(pairs, 2, function(ij) {
        p1 <- ps[ij[1]]; p2 <- ps[ij[2]]
        abs(p1 - p2) / sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / 2)
      })))
    }
    P <- vapply(lvls, function(g) as.numeric(prop.table(table(factor(v[d$ph == g], levels = cats)))), numeric(length(cats)))
    pairs <- combn(seq_along(lvls), 2)
    mean(apply(pairs, 2, function(ij) {
      p1 <- P[-1, ij[1]]; p2 <- P[-1, ij[2]]
      S <- ((diag(p1, nrow = length(p1)) - outer(p1, p1)) + (diag(p2, nrow = length(p2)) - outer(p2, p2))) / 2
      sqrt(max(0, drop(crossprod(p1 - p2, solve(S, p1 - p2)))))
    }))
  }
  rows <- list()
  add_cat <- function(var_col, label, val_match = NULL) {
    v <- as.character(d[[var_col]])
    if (!is.null(val_match)) {
      b <- as.integer(v == val_match)
      p_chi <- suppressWarnings(chisq.test(table(b, d$ph))$p.value)
      cnts <- c(sum(b), vapply(lvls, function(g) sum(b[d$ph == g]), 0L))
      tots <- c(nrow(d), vapply(lvls, function(g) sum(d$ph == g), 0L))
      strs <- sprintf("%s (%.1f)", format(cnts, big.mark=",", trim=TRUE), 100 * cnts / tots)
      rows[[length(rows) + 1L]] <<- data.table(
        item = label, overall = strs[1], ph0 = strs[2], ph1 = strs[3], ph2 = strs[4], ph3 = strs[5],
        p = p_chi, smd = smd_cat(b)
      )
    } else {
      p_chi <- suppressWarnings(chisq.test(table(v, d$ph))$p.value)
      rows[[length(rows) + 1L]] <<- data.table(
        item = label, overall = "", ph0 = "", ph1 = "", ph2 = "", ph3 = "",
        p = p_chi, smd = smd_cat(v)
      )
      for (lv in sort(unique(v))) {
        cnts <- c(sum(v == lv), vapply(lvls, function(g) sum(v[d$ph == g] == lv), 0L))
        tots <- c(nrow(d), vapply(lvls, function(g) sum(d$ph == g), 0L))
        strs <- sprintf("%s (%.1f)", format(cnts, big.mark=",", trim=TRUE), 100 * cnts / tots)
        rows[[length(rows) + 1L]] <<- data.table(
          item = paste0("  ", lv), overall = strs[1], ph0 = strs[2], ph1 = strs[3], ph2 = strs[4], ph3 = strs[5],
          p = NA_real_, smd = NA_real_
        )
      }
    }
  }
  add_cont <- function(var_col, label) {
    v <- as.numeric(d[[var_col]])
    p_aov <- summary(aov(v ~ d$ph))[[1]][["Pr(>F)"]][1]
    all_g <- c(list(v), lapply(lvls, function(g) v[d$ph == g]))
    strs <- vapply(all_g, function(u) sprintf("%.2f (%.2f)", mean(u), sd(u)), "")
    rows[[length(rows) + 1L]] <<- data.table(
      item = label, overall = strs[1], ph0 = strs[2], ph1 = strs[3], ph2 = strs[4], ph3 = strs[5],
      p = p_aov, smd = smd_cont(v)
    )
  }
  add_cat("cohort", "Prospective cohort, n (%)")
  add_cat("region", "Geographic region, n (%)")
  add_cont("age", "Age, years, mean (SD)")
  add_cat("age_group", "Age ≥ 65 years, n (%)", "1_65Plus")
  add_cat("sex", "Female sex, n (%)", "0_Female")
  add_cat("educ_level", "Educational attainment, n (%)")
  add_cat("married", "Married or partnered, n (%)", "1_Married_Partnered")
  add_cat("smoke_now", "Current smoker, n (%)", "1_CurrentSmoker")
  add_cat("hypertension", "Baseline hypertension, n (%)", "1_Yes")
  add_cont("bmi", "Body mass index, kg/m2, mean (SD)")
  add_cont("grip_kg", "Handgrip strength, kg, mean (SD)")
  add_cont("rhgs", "Relative handgrip strength, kg/(kg/m2), mean (SD)")
  add_cont("mau_deficit_sd", "MAU deficit score, SD units, mean (SD)")
  add_cont("time_cmm", "Follow-up duration for CMM, years, mean (SD)")
  add_cat("event_any_cmd", "Crude follow-up any CMD proportion, n (%)", "1")
  add_cat("event_cmm", "Crude follow-up CMM proportion, n (%)", "1")
  lr_p <- pchisq(survdiff(Surv(time_cmm, event_cmm) ~ ph, data = d)$chisq, 3L, lower.tail = FALSE)
  fr <- fixed_risks[match(c("Overall", "0", "1", "2", "3"), level)]
  km_strs <- sprintf("%.2f (%.2f-%.2f)", fr$km_12yr_pct, fr$km_12yr_lo, fr$km_12yr_hi)
  rows[[length(rows) + 1L]] <- data.table(
    item = "Fixed 12-year Kaplan–Meier CMM risk, % (95% CI)",
    overall = km_strs[1], ph0 = km_strs[2], ph1 = km_strs[3], ph2 = km_strs[4], ph3 = km_strs[5],
    p = lr_p, smd = NA_real_
  )
  rbindlist(rows)
}

build_table2_models <- function(d, primary, tests, studies3, pooled, cohort_pairwise, pairwise_meta) {
  cov_sets <- list(m1 = character(), m2 = c("age", "sex"), m3 = adjust)
  fit_m <- lapply(cov_sets, function(cs)
    coxph(reformulate(c("ph", cs, "strata(cohort)"), "Surv(time_cmm, event_cmm)"), data = d, ties = "efron"))
  fit_rhgs <- lapply(cov_sets, function(cs)
    coxph(reformulate(c("rhgs_inv_sd", cs, "strata(cohort)"), "Surv(time_cmm, event_cmm)"), data = d, ties = "efron"))
  z <- qnorm(0.975)
  ext_term <- function(f, term) {
    b <- unname(coef(f)[term]); se <- sqrt(vcov(f)[term, term])
    list(hr = exp(b), lo = exp(b - z * se), hi = exp(b + z * se), p = p_wald(b, se))
  }
  ext_wb <- function(f) {
    co <- coef(f); V <- vcov(f)
    b <- unname(co["ph3"] - co["ph1"])
    se <- sqrt(V["ph3","ph3"] + V["ph1","ph1"] - 2 * V["ph1","ph3"])
    list(hr = exp(b), lo = exp(b - z * se), hi = exp(b + z * se), p = p_wald(b, se))
  }
  out <- list()
  for (lv in c("1","2","3")) {
    e <- lapply(fit_m, ext_term, paste0("ph", lv))
    out[[length(out) + 1L]] <- data.table(
      row_id = paste0("Phenotype_Level_", lv),
      n = sum(d$ph == lv), events = sum(d[ph == lv, event_cmm]),
      m1_hr = e$m1$hr, m1_lo = e$m1$lo, m1_hi = e$m1$hi,
      m2_hr = e$m2$hr, m2_lo = e$m2$lo, m2_hi = e$m2$hi,
      m3_hr = e$m3$hr, m3_lo = e$m3$lo, m3_hi = e$m3$hi, m3_p = e$m3$p
    )
  }
  wb <- lapply(fit_m, ext_wb)
  out[[length(out) + 1L]] <- data.table(
    row_id = "Within_High_BMI_Dynapenic_vs_Robust",
    n = sum(d$high_adiposity == 1), events = sum(d[high_adiposity == 1, event_cmm]),
    m1_hr = wb$m1$hr, m1_lo = wb$m1$lo, m1_hi = wb$m1$hi,
    m2_hr = wb$m2$hr, m2_lo = wb$m2$lo, m2_hi = wb$m2$hi,
    m3_hr = wb$m3$hr, m3_lo = wb$m3$lo, m3_hi = wb$m3$hi, m3_p = wb$m3$p
  )
  er <- lapply(fit_rhgs, ext_term, "rhgs_inv_sd")
  out[[length(out) + 1L]] <- data.table(
    row_id = "Continuous_RHGS_per_1SD_lower",
    n = nrow(d), events = sum(d$event_cmm),
    m1_hr = er$m1$hr, m1_lo = er$m1$lo, m1_hi = er$m1$hi,
    m2_hr = er$m2$hr, m2_lo = er$m2$lo, m2_hi = er$m2$hi,
    m3_hr = er$m3$hr, m3_lo = er$m3$lo, m3_hi = er$m3$hi, m3_p = er$m3$p
  )
  out[[length(out) + 1L]] <- data.table(
    row_id = "RHGS_Quartile_Trend",
    n = nrow(d), events = sum(d$event_cmm),
    m1_hr = tests$trend_hr[1], m1_lo = tests$trend_lo[1], m1_hi = tests$trend_hi[1],
    m2_hr = tests$trend_hr[2], m2_lo = tests$trend_lo[2], m2_hi = tests$trend_hi[2],
    m3_hr = tests$trend_hr[3], m3_lo = tests$trend_lo[3], m3_hi = tests$trend_hi[3], m3_p = tests$trend_p[3]
  )
  for (g in sort(unique(d$cohort))) {
    sub <- d[cohort == g]
    fg1 <- coxph(Surv(time_cmm, event_cmm) ~ ph, data = sub, ties = "efron")
    fg2 <- coxph(Surv(time_cmm, event_cmm) ~ ph + age + sex, data = sub, ties = "efron")
    e1 <- ext_term(fg1, "ph3"); e2 <- ext_term(fg2, "ph3")
    s3 <- studies3[label == g]
    out[[length(out) + 1L]] <- data.table(
      row_id = paste0("Cohort_", g), n = s3$n, events = s3$events,
      m1_hr = e1$hr, m1_lo = e1$lo, m1_hi = e1$hi,
      m2_hr = e2$hr, m2_lo = e2$lo, m2_hi = e2$hi,
      m3_hr = s3$hr, m3_lo = s3$lo, m3_hi = s3$hi, m3_p = s3$p
    )
  }
  for (mr in list(list(id = "Meta_Full_4Phenotype", tab = pooled),
                  list(id = "Meta_Pairwise_2Group", tab = pairwise_meta))) {
    tb <- mr$tab
    out[[length(out) + 1L]] <- data.table(
      row_id = mr$id, n = tb$n, events = tb$events,
      m1_hr = NA_real_, m1_lo = NA_real_, m1_hi = NA_real_,
      m2_hr = NA_real_, m2_lo = NA_real_, m2_hi = NA_real_,
      m3_hr = tb$hr, m3_lo = tb$lo, m3_hi = tb$hi, m3_p = tb$p
    )
  }
  rbindlist(out)
}

cox_audit_diagnostics <- function(d, ext, primary) {
  zph_pair <- function(fit, term_name) {
    zt <- cox.zph(fit)$table
    c(exp_p = unname(zt[term_name, "p"]), glob_p = unname(zt["GLOBAL", "p"]))
  }
  pair_row <- function(fit, spec) {
    co <- coef(fit); V <- vcov(fit)
    b3 <- unname(co["ph3"]); se3 <- sqrt(V["ph3","ph3"])
    bw <- unname(co["ph3"] - co["ph1"])
    sew <- sqrt(V["ph3","ph3"] + V["ph1","ph1"] - 2 * V["ph1","ph3"])
    zp <- zph_pair(fit, "ph")
    data.table(
      specification = spec, effect_measure = "HR", n = fit$n, events = fit$nevent,
      joint_hr = exp(b3), joint_lo = exp(b3 - 1.96 * se3), joint_hi = exp(b3 + 1.96 * se3),
      joint_p = p_wald(b3, se3),
      within_high_bmi_hr = exp(bw), within_high_bmi_lo = exp(bw - 1.96 * sew),
      within_high_bmi_hi = exp(bw + 1.96 * sew), within_high_bmi_p = p_wald(bw, sew),
      schoenfeld_exposure_p = zp[["exp_p"]], schoenfeld_global_p = zp[["glob_p"]]
    )
  }

  # 1. Alternative BMI ≥ 24 kg/m2 across all Asian cohorts (CHARLS, KLOSA) and ≥ 25 elsewhere
  d24 <- copy(d)
  d24[, ph := factor(2L * low_muscle + as.integer(!(bmi < ifelse(cohort %in% c("CHARLS","KLOSA"), 24, 25))), levels = 0:3)]
  # 2. Uniform WHO BMI ≥ 25 kg/m2 across all 7 cohorts
  d25 <- copy(d)
  d25[, ph := factor(2L * low_muscle + as.integer(!(bmi < 25)), levels = 0:3)]
  # 3. Exclude UKHLS lacking both baseline history questionnaire and HbA1c (1,601 excluded → n = 104,729)
  d_uk1 <- d[!(cohort == "UKHLS" & baseline_questionnaire_observed == 0 & is.na(hba1c))]
  # 4. Exclude UKHLS lacking baseline history questionnaire (4,172 excluded → n = 102,158)
  d_uk2 <- d[!(cohort == "UKHLS" & baseline_questionnaire_observed == 0)]
  # 5. Exclude death-only follow-up participants (4,748 excluded → n = 101,582)
  d_nodeath <- d[death_only_followup == 0]
  # 6. Missing covariates modeled as explicit Unknown category (no mode or zero fill)
  d_unk <- copy(d)
  f_unk <- coxph(Surv(time_cmm, event_cmm) ~ ph + age + sex + factor(educ_level_raw) +
                   factor(married_raw) + factor(smoke_now_raw) + factor(hypertension_raw) +
                   strata(cohort), data = d_unk, ties = "efron")
  # 7. Piecewise follow-up intervals (0-6 yr vs >6 yr)
  sp <- as.data.table(survSplit(Surv(time_cmm, event_cmm) ~ ., data = as.data.frame(d[, .(
    time_cmm, event_cmm, ph, rhgs_inv_sd, high_adiposity, age, sex, educ_level, married, smoke_now, hypertension, cohort
  )]), cut = 6, episode = "period"))
  f_p1 <- coxph(Surv(tstart, time_cmm, event_cmm) ~ ph + age + sex + educ_level + married +
                  smoke_now + hypertension + strata(cohort), data = sp[period == 1], ties = "efron")
  f_p2 <- coxph(Surv(tstart, time_cmm, event_cmm) ~ ph + age + sex + educ_level + married +
                  smoke_now + hypertension + strata(cohort), data = sp[period == 2], ties = "efron")
  # 8. Continuous RHGS Schoenfeld and piecewise checks (overall AND separately within high-BMI stratum!)
  f_rhgs <- model3(d, "rhgs_inv_sd")
  f_rhgs_hb <- model3(d[high_adiposity == 1], "rhgs_inv_sd")
  f_r1 <- coxph(Surv(tstart, time_cmm, event_cmm) ~ rhgs_inv_sd + age + sex + educ_level + married +
                  smoke_now + hypertension + strata(cohort), data = sp[period == 1], ties = "efron")
  f_r1_hb <- coxph(Surv(tstart, time_cmm, event_cmm) ~ rhgs_inv_sd + age + sex + educ_level + married +
                     smoke_now + hypertension + strata(cohort), data = sp[period == 1 & high_adiposity == 1], ties = "efron")
  f_r2 <- coxph(Surv(tstart, time_cmm, event_cmm) ~ rhgs_inv_sd + age + sex + educ_level + married +
                  smoke_now + hypertension + strata(cohort), data = sp[period == 2], ties = "efron")
  f_r2_hb <- coxph(Surv(tstart, time_cmm, event_cmm) ~ rhgs_inv_sd + age + sex + educ_level + married +
                     smoke_now + hypertension + strata(cohort), data = sp[period == 2 & high_adiposity == 1], ties = "efron")
  cont_row <- function(fit_all, fit_hb, spec) {
    b <- unname(coef(fit_all)["rhgs_inv_sd"]); se <- sqrt(vcov(fit_all)["rhgs_inv_sd","rhgs_inv_sd"])
    bh <- unname(coef(fit_hb)["rhgs_inv_sd"]); seh <- sqrt(vcov(fit_hb)["rhgs_inv_sd","rhgs_inv_sd"])
    zp <- zph_pair(fit_all, "rhgs_inv_sd")
    data.table(
      specification = spec, effect_measure = "HR", n = fit_all$n, events = fit_all$nevent,
      joint_hr = exp(b), joint_lo = exp(b - 1.96 * se), joint_hi = exp(b + 1.96 * se),
      joint_p = p_wald(b, se),
      within_high_bmi_hr = exp(bh), within_high_bmi_lo = exp(bh - 1.96 * seh),
      within_high_bmi_hi = exp(bh + 1.96 * seh), within_high_bmi_p = p_wald(bh, seh),
      schoenfeld_exposure_p = zp[["exp_p"]], schoenfeld_global_p = zp[["glob_p"]]
    )
  }
  # 9. External LASI & KNHANES under BMI ≥ 24 kg/m2 cutoff (Logistic OR; Schoenfeld PH not applicable → NA_real_)
  ext_rows <- rbindlist(lapply(c("LASI","KNHANES"), function(coh) {
    s <- copy(ext[cohort == coh & !is.na(cmm_prev)])
    s[, ph24 := factor(2L * low_muscle + as.integer(!(bmi < 24)), levels = 0:3)]
    cov <- adjust[vapply(s[, ..adjust], uniqueN, 0L) > 1]
    fit <- glm(reformulate(c("ph24", cov), "cmm_prev"), data = s, family = binomial())
    co <- coef(fit); V <- vcov(fit)
    b3 <- unname(co["ph243"]); se3 <- sqrt(V["ph243","ph243"])
    bw <- unname(co["ph243"] - co["ph241"])
    sew <- sqrt(V["ph243","ph243"] + V["ph241","ph241"] - 2 * V["ph241","ph243"])
    data.table(
      specification = paste0("External_", coh, "_BMI24_OR"), effect_measure = "OR",
      n = nobs(fit), events = sum(fit$y),
      joint_hr = exp(b3), joint_lo = exp(b3 - 1.96 * se3), joint_hi = exp(b3 + 1.96 * se3),
      joint_p = p_wald(b3, se3),
      within_high_bmi_hr = exp(bw), within_high_bmi_lo = exp(bw - 1.96 * sew),
      within_high_bmi_hi = exp(bw + 1.96 * sew), within_high_bmi_p = p_wald(bw, sew),
      schoenfeld_exposure_p = NA_real_, schoenfeld_global_p = NA_real_
    )
  }))

  stopifnot(nrow(d_uk1) == 104729L, nrow(d_uk2) == 102158L, nrow(d_nodeath) == 101582L)
  rbind(
    pair_row(primary, "Primary_Model3_Regional_BMI"),
    pair_row(model3(d24), "Asian_BMI_24_Cutoff"),
    pair_row(model3(d25), "Uniform_WHO_BMI_25_Cutoff"),
    pair_row(model3(d_uk1), "Excl_UKHLS_No_Questionnaire_And_No_HbA1c"),
    pair_row(model3(d_uk2), "Excl_UKHLS_No_Baseline_Questionnaire"),
    pair_row(model3(d_nodeath), "Excl_Death_Only_Followup"),
    pair_row(f_unk, "Missing_Covariates_Explicit_Unknown"),
    pair_row(f_p1, "Piecewise_Followup_0_to_6_Years"),
    pair_row(f_p2, "Piecewise_Followup_Over_6_Years"),
    cont_row(f_rhgs, f_rhgs_hb, "Continuous_RHGS_Overall"),
    cont_row(f_r1, f_r1_hb, "Continuous_RHGS_0_to_6_Years"),
    cont_row(f_r2, f_r2_hb, "Continuous_RHGS_Over_6_Years"),
    ext_rows
  )
}
