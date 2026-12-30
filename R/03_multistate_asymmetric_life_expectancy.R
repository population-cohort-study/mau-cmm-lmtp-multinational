# Four disease states with cohort-stratified cause-specific hazards.
# Times in the panel denote examinations and deaths follow the last visit.
ms_panel <- function(panel, exposure) {
  exact <- exposure == "severe_vs_ref"
  if (exact) panel <- panel[substr(mau_pheno4, 1, 1) %in% c("0", "3")]
  marker <- if (exact) "mau_severe_binary" else exposure
  dat <- data.frame(
    id = panel$person_id, t = panel$time_years, st = panel$state_num,
    x = panel[[marker]], decade = (panel$age - 60) / 10,
    male = as.numeric(panel$sex == "1_Male")
  )
  Q <- rbind(c(0, .011, .019, .001), c(0, 0, 0, .034),
             c(0, 0, 0, .035), c(0, 0, 0, 0))
  # Use a wider Hessian step for the binary models, where several
  # transition intensities are nearly equal.
  step <- if (marker == "rhgs_inv_sd") .001 else .01
  fit <- msm::msm(st ~ t, subject = id, data = dat, qmatrix = Q,
                  covariates = ~ x + decade + male, method = "BFGS",
                  control = list(fnscale = 1500, maxit = 400, reltol = 1e-10,
                                 ndeps = rep(step, 20)))
  stopifnot(isTRUE(fit$foundse), fit$opt$convergence == 0L)
  min_eigen <- min(eigen(fit$opt$hessian, symmetric = TRUE, only.values = TRUE)$values)
  stopifnot(min_eigen > 0)
  n <- length(unique(dat$id))
  h <- msm::hazard.msm(fit)$x
  se <- log(h[,3] / h[,1]) / qnorm(.975)
  r <- data.frame(exposure, transition = 1:5, n, visits = nrow(dat),
                  hr = h[,1], lo = h[,2], hi = h[,3], se, beta = log(h[,1]),
                  p = 2 * pnorm(-abs(log(h[,1]) / se)), row.names = NULL)
  # Equal-sex standardization integrates probabilities on their natural scale.
  prob <- function(x, year) {
    mat <- function(m) {
      as.matrix(msm::pmatrix.msm(fit, t = year,
                       covariates = list(x = x, decade = 0, male = m)))
    }
    M <- (mat(0) + mat(1)) / 2
    stopifnot(all(abs(rowSums(M)-1) < 1e-7), min(M) > -1e-7)
    data.frame(exposure, level = if (exact) x*3 else x, year,
               origin = c("S0","S1a","S1b","S2"), S0 = M[,1], S1a = M[,2],
               S1b = M[,3], S2 = M[,4], row.names = NULL)
  }
  mats <- rbindlist(lapply(0:1, function(x)
    rbindlist(lapply(0:10, function(t) prob(x, t)))))
  cat(sprintf("Markov model %s, n = %d, %d visits, deviance %.4f, convergence %d\n",
              exposure, n, nrow(dat), fit$minus2loglik, fit$opt$convergence))
  list(intensity = r, occupation = mats[origin == "S0"],
       matrices = mats[year %in% c(4,8,10)],
       diagnostics = data.frame(exposure, n, visits = nrow(dat), hessian_step = step,
                                min_eigen, max_abs_score = max(abs(fit$deriv))/2,
                                deviance = fit$minus2loglik, code = fit$opt$convergence))
}

# Reconcile disease histories against every available examination.
ms_audit <- function(d, panel, core) {
  stopifnot(nrow(d) == 106330L, uniqueN(d$person_id) == nrow(d),
            nrow(panel) == 430299L, uniqueN(panel$person_id) == 101582L,
            nrow(core) == 142502L, uniqueN(core$person_id) == 31832L)
  a <- panel[, .(person_id, time_years, state_num)]
  a[, origin := shift(state_num), by = person_id]
  a[, elapsed := time_years - shift(time_years), by = person_id]
  stopifnot(all(a[is.na(origin), state_num == 1 & time_years == 0]),
            all(a[!is.na(origin), elapsed > 0]))
  allowed <- c(11,12,13,14,22,24,33,34)
  stopifnot(all(a[!is.na(origin), (10*origin + state_num) %in% allowed]))
  histories <- a[state_num > 1, .(first = state_num[1]-1L, onset = time_years[1],
                                  cmm = as.integer(any(state_num == 4)),
                                  end = max(time_years)), by = person_id]
  idx <- match(histories$person_id, d$person_id)
  stopifnot(length(idx) == sum(d$event_any_cmd), !anyNA(idx),
            all(histories$first == d$first[idx]), all(histories$onset == d$time_any_cmd[idx]),
            all(histories$cmm == d$event_cmm[idx]),
            all(histories$end[histories$cmm == 1L] == d$time_cmm[idx][histories$cmm == 1L]))
  tally <- function(z) {
    z <- z[, .(person_id, state_num)]
    z[, prior := shift(state_num), by = person_id]
    z[!is.na(prior), .(count = .N), by = .(origin = prior, destination = state_num)]
  }
  rbindlist(list(all7 = tally(panel), core = tally(core)), idcol = "panel")
}

ms_selection <- function(d, panel) {
  visit <- panel[, .(person_id, cohort, time_years, state_num)]
  visit[, year := time_years + d$t0_year[match(person_id, d$person_id)]]
  visit[, gap := time_years - shift(time_years), by = person_id]
  stopifnot(!anyNA(visit$year))
  final <- visit[, .(last_exam = max(time_years)), by = person_id]
  single <- d[first %in% 1:2]
  single[, ":="(last_exam = final$last_exam[match(person_id, final$person_id)],
                pathway = c("S1a", "S1b")[first],
                entered = time_cmm > time_any_cmd,
                death = death_flag %in% 1L)]
  stopifnot(!anyNA(single$last_exam), all(!(single$last_exam < single$time_any_cmd)),
            all(!(single$time_cmm < single$time_any_cmd)))
  single[, status := fifelse(entered, "Entered_Stage2", "Not_Entered_Stage2")]
  single[, at_last := last_exam == time_any_cmd]
  # Classify non-entrants by documented death first, then each person's
  # own last examination. Death without another exam can still add time.
  selection <- single[, .(
    n = .N, onset_at_final_exam = sum(!entered & !death & at_last),
    pre_subsequent_wave_death = sum(!entered & death),
    right_censored_without_post_onset_exam = sum(!entered & !death & !at_last),
    death_only_after_onset = sum(entered & death & at_last),
    death_unlinked = sum(death_linkage == 0L),
    age_mean = mean(age), age_sd = sd(age), female_pct = 100 * mean(sex == "0_Female"),
    bmi_mean = mean(bmi), rhgs_mean = mean(rhgs), rhgs_sd = sd(rhgs),
    dynapenic_high_pct = 100 * mean(mau_severe_binary == 1L)
  ), by = .(pathway, status)]
  setorder(selection, pathway, status)
  stopifnot(identical(selection$n, c(5352L,2479L,9135L,4424L)),
            selection[status == "Not_Entered_Stage2", all(n == onset_at_final_exam +
               pre_subsequent_wave_death + right_censored_without_post_onset_exam)])
  selection[, ":="(smd_age = (age_mean[1] - age_mean[2]) / sqrt(mean(age_sd^2)),
                  smd_rhgs = (rhgs_mean[1] - rhgs_mean[2]) / sqrt(mean(rhgs_sd^2))),
            by = pathway]

  # Count visit waves, preserving all distinct calendar assessments. The
  # three years of CHARLS wave 6 represent one numbered wave.
  waves <- visit[, .(panel_n = uniqueN(person_id), panel_visits = .N,
                    calendar_assessments = uniqueN(year),
                    waves = uniqueN(if (cohort[1] == "CHARLS") pmin(year,2021) else year),
                    examination_years = paste(sort(unique(year)), collapse = ", "),
                    interval_median = median(gap, na.rm = TRUE),
                    interval_q1 = quantile(gap, .25, na.rm = TRUE, names = FALSE),
                    interval_q3 = quantile(gap, .75, na.rm = TRUE, names = FALSE)),
                 by = cohort]
  counts <- d[, .(n = .N, s0_to_s1a = sum(first == 1L), s0_to_s1b = sum(first == 2L),
                  s0_to_s2_same_interval = sum(first == 3L),
                  same_interval_pct_of_cmm = 100 * sum(first == 3L) / sum(event_cmm),
                  s1a_to_s2 = sum(first == 1L & event_cmm == 1L),
                  s1b_to_s2 = sum(first == 2L & event_cmm == 1L),
                  total_cmm = sum(event_cmm)), by = cohort]
  waves <- merge(counts, waves, by = "cohort")
  waves[, ascertainment := fcase(
    cohort == "UKHLS", paste("Entry exclusions from positive history or HbA1c ≥ 48 mmol/mol.",
      "Follow-up diabetes item 14 (waves 3-9), type 2 diabetes item 34 (10-14), CVD items 3-7."),
    cohort == "KLOSA", "Diabetes item and CMM state, with CVD inferred from the paired measures.",
    cohort == "MHAS", paste("Entry diabetes, heart attack and stroke items.",
      "Follow-up diabetes item and CMM state, with CVD inferred from the paired measures."),
    default = "CVD indicator and CMM state, with diabetes inferred from the paired measures.")]
  stopifnot(nrow(waves) == 7L, sum(waves$total_cmm) == 3786L,
            waves[, all(s0_to_s2_same_interval + s1a_to_s2 + s1b_to_s2 == total_cmm)])
  list(stage2_selection = selection, cohort_waves = waves)
}

# Nested partial-likelihood tests use identical risk sets and BMI spline
# bases. The grip contrast uses the fitted knots and sandwich covariance.
ms_joint_spline <- function(s, out, adjust) {
  fit <- function(grip, full = FALSE) {
    formula <- reformulate(c(grip, "splines::ns(bmi, df = 3)", adjust), response = out)
    if (full) coxph(formula, data = s, ties = "efron", na.action = na.fail,
                    cluster = subject, robust = TRUE, x = TRUE, model = TRUE)
    else coxph(formula, data = s, ties = "efron", na.action = na.fail)
  }
  f <- fit("splines::ns(grip_age_inv_sd, df = 3)", TRUE)
  lr <- function(g, df) {
    delta <- 2 * (f$loglik[2] - g$loglik[2])
    stopifnot(f$n == g$n, f$nevent == g$nevent, length(coef(f)) - length(coef(g)) == df,
              all(is.finite(coef(g))), !(delta < -1e-7))
    unname(max(0, delta))
  }
  overall <- lr(fit(NULL), 3L)
  nonlinear <- lr(fit("grip_age_inv_sd"), 2L)
  basis <- f$model[[2L]]
  pos <- which(startsWith(names(coef(f)), "splines::ns(grip_age_inv_sd"))
  stopifnot(inherits(basis, "ns"), length(pos) == 3L, all(is.finite(coef(f))))
  dx <- drop(diff(predict(basis, c(0,1))))
  b <- sum(dx * coef(f)[pos])
  se <- sqrt(drop(crossprod(dx, f$var[pos,pos] %*% dx)))
  z <- qnorm(.975)
  data.frame(grip_overall_chisq = overall, grip_overall_df = 3L,
             grip_overall_p = pchisq(overall, 3, lower.tail = FALSE),
             grip_nonlinear_chisq = nonlinear, grip_nonlinear_df = 2L,
             grip_nonlinear_p = pchisq(nonlinear, 2, lower.tail = FALSE),
             spline_beta = b, spline_se = se, spline_hr = exp(b),
             spline_lo = exp(b - z * se), spline_hi = exp(b + z * se),
             spline_p = 2 * pnorm(-abs(b / se)))
}

ms_cox <- function(d) {
  # A change in state is recorded at first detection. Entrants without time
  # following first detection do not contribute post-onset person-time.
  causes <- list(
    list(trans = 1L, type = "reset"),
    list(trans = 2L, type = "reset"),
    list(trans = 3L, type = "reset"),
    list(trans = 4L, type = "reset"),
    list(trans = 5L, type = "reset"),
    list(trans = 4L, type = "forward"),
    list(trans = 5L, type = "forward"))
  overall <- list(trans = 0L, type = "overall")
  adjust <- c("age", "sex", "educ_level", "married", "smoke_now", "hypertension", "strata(cohort)")
  d[, ":="(grip_age_inv_sd = -as.numeric(scale(resid(lm(grip_kg ~ age)))),
           bmi_sd = as.numeric(scale(bmi))), by = .(cohort, sex)]
  stopifnot(all(is.finite(d$grip_age_inv_sd)), all(is.finite(d$bmi_sd)))
  fit_one <- function(spec, exposure) {
    j <- spec$trans
    idx <- if (!(j > 3L)) seq_len(nrow(d)) else
      which(d$first == (j-3L) & d$time_cmm > d$time_any_cmd)
    s <- d[idx, .(cohort, age, sex, educ_level, married, smoke_now, hypertension,
                  mau_pheno4, rhgs_inv_sd, mau_deficit_sd, first,
                  event_cmm, time_any_cmd, time_cmm, bmi, grip_age_inv_sd, bmi_sd)]
    if (j == 0L) {
      s[, ":="(y = event_cmm, duration = time_cmm)]
    } else if (!(j > 3L)) {
      s[, ":="(y = as.integer(first == j), duration = time_any_cmd)]
    } else {
      s[, ":="(y = event_cmm, duration = time_cmm - time_any_cmd)]
    }
    out <- switch(spec$type, forward = "Surv(time_any_cmd,time_cmm,y)",
                  overall = "Surv(time_cmm,event_cmm)", reset = "Surv(duration,y)")
    joint <- identical(exposure, "joint_continuous")
    variables <- if (joint) c("grip_age_inv_sd", "bmi_sd") else exposure
    s[, subject := .I]
    fit <- coxph(reformulate(c(variables, adjust), response = out), data = s, ties = "efron",
                 cluster = subject, robust = TRUE, x = TRUE, y = TRUE, na.action = na.fail)
    pos <- if (joint) match(variables, names(coef(fit))) else which(startsWith(names(coef(fit)), exposure))
    if (exposure == "mau_pheno4") stopifnot(identical(names(coef(fit))[pos],
      paste0("mau_pheno4", sort(unique(d$mau_pheno4))[-1])))
    b <- unname(coef(fit)[pos])
    se <- sqrt(diag(fit$var)[pos])
    infl <- matrix(0, nrow(d), length(pos))
    infl[idx,] <- residuals(fit, type = "dfbeta")[,pos,drop = FALSE]
    stopifnot(all(is.finite(b)), max(abs(crossprod(infl)-fit$var[pos,pos])) < 1e-8)
    z <- qnorm(.975)
    tab <- data.frame(transition = j, clock = spec$type, exposure, level = seq_along(b),
                      n = nrow(s), events = sum(s$y), person_years = sum(s$duration),
                      per1000 = 1000 * sum(s$y) / sum(s$duration),
                      beta = b, se, hr = exp(b), lo = exp(b - z*se),
                      hi = exp(b + z*se), p = 2*pnorm(-abs(b/se)))
    if (joint) {
      spl <- ms_joint_spline(s, out, adjust)
      row <- tab[1, c("transition","clock","n","events","person_years")]
      for (k in c("beta", "se", "hr", "lo", "hi", "p")) {
        row[[paste0("grip_",k)]] <- tab[[k]][1L]
        row[[paste0("bmi_",k)]] <- tab[[k]][2L]
      }
      return(list(tab = cbind(row, spl), influence = infl, beta = b))
    }
    list(tab = tab, influence = infl)
  }
  # Stacking subject-level coefficient influence vectors retains the
  # within-person covariance between competing transitions.
  compare <- function(f1, f2) {
    diff <- f1$tab$beta - f2$tab$beta
    V <- crossprod(f1$influence - f2$influence)
    se <- sqrt(diag(V))
    z <- qnorm(.975)
    chisq <- as.numeric(crossprod(diff, solve(V, diff)))
    spec <- f1$tab[1, c("clock", "exposure")]
    cmp <- paste(f1$tab$transition[1], f2$tab$transition[1], sep = "-")
    list(contrasts = data.frame(comparison = cmp, clock = spec$clock, exposure = spec$exposure,
          level = seq_along(diff), beta = diff, se, ratio = exp(diff),
          lo = exp(diff - z*se), hi = exp(diff + z*se), p = 2*pnorm(-abs(diff/se))),
         joint = data.frame(comparison = cmp, spec, chisq, df = length(diff),
                  p = pchisq(chisq, length(diff), lower.tail = FALSE)))
  }
  phenotype <- lapply(causes, fit_one, exposure = "mau_pheno4")
  models <- lapply(c("mau_pheno4","rhgs_inv_sd","mau_deficit_sd"), function(x) {
    fits <- if (x == "mau_pheno4") phenotype else lapply(causes, fit_one, exposure = x)
    contrasts <- list(compare(fits[[1]], fits[[2]]), compare(fits[[5]], fits[[4]]),
                      compare(fits[[7]], fits[[6]]))
    cat("Cause-specific hazards and Wald tests completed for", x, "\n")
    list(cox = rbindlist(lapply(fits, "[[", "tab")),
         asymmetry = rbindlist(lapply(contrasts, "[[", "contrasts")),
         joint = rbindlist(lapply(contrasts, "[[", "joint")))
  })
  legacy <- lapply(setNames(names(models[[1]]),names(models[[1]])),
                   function(k) rbindlist(lapply(models, "[[", k)))
  # Columns are differences from the same three fitted coefficients.
  C <- cbind(HighBMI_Dynapenic_vs_Robust = c(-1,0,1),
             NormalBMI_Dynapenic_vs_Robust = c(0,1,0),
             Robust_HighBMI_vs_NormalBMI = c(1,0,0),
             Dynapenic_HighBMI_vs_Robust_NormalBMI = c(0,0,1))
  direct <- function(fit) {
    x <- fit$tab
    b <- x$beta
    V <- crossprod(fit$influence)
    inf <- fit$influence %*% C
    theta <- as.numeric(crossprod(C,b))
    se <- sqrt(colSums(inf^2))
    z <- qnorm(.975)
    tab <- data.frame(transition = x$transition[1], clock = x$clock[1],
                      contrast = colnames(C), n = x$n[1], events = x$events[1],
                      beta = theta, se, hr = exp(theta), lo = exp(theta-z*se),
                      hi = exp(theta+z*se), p = 2*pnorm(-abs(theta/se)),
                      beta1 = b[1], beta2 = b[2], beta3 = b[3],
                      var1 = V[1,1], var2 = V[2,2], var3 = V[3,3], cov13 = V[1,3],
                      row.names = NULL)
    list(tab = tab, influence = inf, beta = theta)
  }
  # The first three transitions start at entry, so the two clocks coincide.
  report <- function(fits) {
    both <- rbindlist(lapply(fits, "[[", "tab"))
    rbind(both, copy(both[transition %in% 1:3])[, clock := "forward"])[
      order(match(clock, c("overall","reset","forward")), transition)]
  }
  paired <- function(fits, labels, field) {
    contrast <- function(i,j) {
      a <- fits[[i]]
      b <- fits[[j]]
      diff <- a$beta - b$beta
      se <- sqrt(colSums((a$influence - b$influence)^2))
      z <- qnorm(.975)
      result <- data.table(comparison = paste0(a$tab$transition[1], "-", b$tab$transition[1]),
                           clock = a$tab$clock[1], term = labels,
                           beta = diff, se, ratio = exp(diff), lo = exp(diff - z*se),
                           hi = exp(diff + z*se), p = 2*pnorm(-abs(diff/se)),
                           var_a = colSums(a$influence^2), var_b = colSums(b$influence^2),
                           covariance = colSums(a$influence * b$influence))
      setnames(result, "term", field)
      result
    }
    # Overall CMM precedes the seven distinct transition fits.
    rbind(contrast(2,3), contrast(6,5), contrast(8,7))
  }
  within <- lapply(c(list(fit_one(overall, "mau_pheno4")), phenotype), direct)
  continuous <- lapply(c(list(overall), causes), fit_one, exposure = "joint_continuous")
  cat("Completed direct contrasts, paired pathway tests and nonlinear joint models.\n")
  c(legacy, list(within_bmi = report(within),
                 within_bmi_asymmetry = paired(within, colnames(C), "contrast"),
                 joint_continuous = report(continuous),
                 joint_continuous_asymmetry = paired(continuous, c("grip_age_inv_sd", "bmi_sd"), "exposure")))
}

# The disease panels end at CMM. Restore the final contact for these cases
# from the same interview waves and component rules as the source cohort.
ms_followup <- function(d) {
  calendar <- list(
    CHARLS = c("2"=2013,"3"=2015,"4"=2018,"5"=2020,"6_2021"=2021,
               "6_2022"=2022,"6_2023"=2023),
    HRS = c("11"=2012,"12"=2014,"13"=2016,"14"=2018,"16"=2022),
    SHARE = c("6"=2015,"7"=2017,"8"=2019,"9"=2022),
    KLOSA = c("3"=2010,"5"=2014,"7"=2018,"8"=2020),
    MHAS = c("4"=2015,"5"=2018,"6"=2021)
  )
  read_waves <- function(name) {
    key <- if (name == "HRS") "hrs_person_id" else "merge_id"
    z <- fread(file.path("data_raw",name,"extract.csv"),
               colClasses = setNames("character",key), na.strings = c("","NA","NaN"))
    setnames(z, tolower(names(z)))
    setnames(z, key, "key_id")
    z[, key_id := sub("\\.0+$","",trimws(key_id))]
    stopifnot(!anyDuplicated(z$key_id))
    z
  }
  contact <- function(name) {
    a <- read_waves(name)
    if (name == "SHARE") a <- merge(a, read_waves("SHARE_w67"), by = "key_id", all.x = TRUE)
    z <- d[cohort == name]
    k <- match(z$person_id, paste0(name, "_", a$key_id))
    stopifnot(!anyNA(k))
    yrs <- calendar[[name]]
    last <- numeric(nrow(z))
    for (w in names(yrs)) {
      composite <- a[[paste0("cmm_state_w", w)]][k]
      direct <- if (name %in% c("KLOSA", "MHAS")) paste0("r", w, "diabe") else paste0("cvd_w", w)
      item <- a[[direct]][k]
      # A single diagnosis on the composite requires an identified component.
      observed <- composite %in% c(0,2) | item %in% 1 |
        (composite %in% 1 & item %in% 0)
      last <- pmax(last, ifelse(observed, yrs[[w]] - z$t0_year, 0))
    }
    death <- z$death_year - z$t0_year
    use_gap <- is.na(death) | !(death > last)
    cens <- ifelse(z$death_flag == 1, ifelse(use_gap, last + .5, death), last)
    stopifnot(all(!(cens < z$time_cmm)), all(cens[z$event_cmm == 0] == z$time_cmm[z$event_cmm == 0]),
              all(!(last[z$event_cmm == 1] < z$time_cmm[z$event_cmm == 1])))
    data.table(person_id = z$person_id, end = cens, fallback = z$death_flag == 1 & use_gap)
  }
  fin <- rbindlist(lapply(names(calendar), contact))
  d <- cbind(d, fin[match(d$person_id,fin$person_id), .(end, fallback)])
  stopifnot(nrow(d) == 87301L, !anyNA(d$end), all(d$end > 0))
  d
}

# Annual person-time in each transient state. S3 is absorbing death.
ms_intervals <- function(d) {
  spell <- function(state, k, start, stop, destination) {
    data.table(subject = which(k), state, start = start[k], stop = stop[k], dst = destination[k])
  }
  dead <- ifelse(d$death_flag == 1, 5L, 0L)
  post <- ifelse(d$event_cmm == 1, 4L, dead)
  z <- rbindlist(list(
    spell("S0", rep(TRUE, nrow(d)), numeric(nrow(d)), d$time_any_cmd,
          ifelse(d$first == 0L, dead, 1L + d$first)),
    spell("S1a", d$first == 1L, d$time_any_cmd, d$time_cmm, post),
    spell("S1b", d$first == 2L, d$time_any_cmd, d$time_cmm, post),
    spell("S2", d$event_cmm == 1L, d$time_cmm, d$end, dead)
  ))
  stopifnot(all(!(z$stop < z$start)), !any(z$dst > 0L & z$stop == z$start),
            all(d$age %% 1 == 0), all(z$start %% 1 == 0))
  z <- z[stop > start]
  m <- ceiling(z$stop - z$start)
  rows <- rep(seq_len(nrow(z)), m)
  year <- sequence(m) - 1
  idx <- z$subject[rows]
  rem <- z$stop[rows] - z$start[rows] - year
  obs <- data.table(age = d$age[idx] + z$start[rows] + year + .5,
                    sex = d$sex[idx], cohort = d$cohort[idx],
                    phenotype = d$mau_pheno4[idx], state = z$state[rows],
                    py = pmin(1, rem), dst = ifelse(!(rem > 1), z$dst[rows], 0L))
  stopifnot(sum(obs$py) == sum(d$end), sum(obs$dst == 5L) == sum(d$death_flag),
            sum(obs$dst == 4L) == sum(d$event_cmm))
  obs[, .(py = sum(py), diabetes = sum(dst == 2L), cvd = sum(dst == 3L),
          cmm = sum(dst == 4L), death = sum(dst == 5L)),
      by = .(age, sex, cohort, phenotype, state)]
}

ms_rates <- function(obs, profiles, B) {
  # Death hazards share cohort, sex and phenotype effects, with different
  # baselines and age gradients by state. This stabilizes sparse strata.
  obs[, decade := (age - 60) / 10]
  one <- function(z, response) {
    rhs <- if (response == "death") "state * decade" else "decade"
    f <- as.formula(paste(response, "~", rhs, "+ sex + cohort + phenotype + offset(log(py))"))
    model <- glm(f, family = poisson(), data = z, na.action = na.fail)
    b <- coef(model)
    V <- vcov(model)
    stopifnot(isTRUE(model$converged), all(is.finite(b)), all(is.finite(V)))
    sims <- sweep(matrix(rnorm(B * length(b)), nrow = B) %*% chol(V), 2, b, "+")
    list(model = model, sims = rbind(b,sims), events = sum(z[[response]]), py = sum(z$py))
  }
  fits <- list(S0_DM = one(obs[state == "S0"], "diabetes"),
               S0_CVD = one(obs[state == "S0"], "cvd"),
               S0_CMM = one(obs[state == "S0"], "cmm"),
               DM_CMM = one(obs[state == "S1a"], "cmm"),
               CVD_CMM = one(obs[state == "S1b"], "cmm"),
               Death = one(obs, "death"))
  coefs <- rbindlist(lapply(names(fits), function(nm) {
    f <- fits[[nm]]
    b <- coef(f$model)
    se <- sqrt(diag(vcov(f$model)))
    data.frame(model = nm, term = names(b), events = f$events, person_years = f$py,
               beta = as.numeric(b), se = as.numeric(se), rate_ratio = exp(b),
               lo = exp(b-qnorm(.975)*se), hi = exp(b+qnorm(.975)*se),
               p = 2*pnorm(-abs(b/se)), log_p = log(2) + pnorm(-abs(b/se), log.p = TRUE),
               row.names = NULL)
  }))
  # Each draw specifies a complete trajectory across all ages and groups.
  changes <- function(fit, origin) {
    X <- function(a) {
      tmp <- transform(profiles, decade = a, state = origin, py = 1)
      mod <- fit$model
      mm <- model.matrix(delete.response(terms(mod)), tmp, contrasts.arg = mod$contrasts, xlev = mod$xlevels)
      stopifnot(identical(colnames(mm),names(coef(mod))))
      as.vector(fit$sims %*% t(mm))
    }
    a <- X(0)
    b <- X(1)
    list(base = a, slope = (b-a)/10)
  }
  states <- c("S0","S0","S0","S1a","S1b","S0","S1a","S1b","S2")
  laws <- Map(changes, fits[c(1:5,rep(6,4))], states)
  list(coefs = coefs, base = do.call(cbind, lapply(laws, "[[", "base")),
       slope = do.call(cbind, lapply(laws, "[[", "slope")))
}

# Integrate the continuous-time chain within each year by uniformization.
# The omitted absorbing probability is death. Annual transition rewards
# count fractions of years, including years with multiple state changes.
ms_expectancy <- function(rates, start) {
  n <- nrow(rates$base)
  p <- matrix(0, n, 4L)
  p[,1] <- 1
  years <- 0 * p
  for (a in start:99) {
    r <- exp(rates$base + (a + .5 - 60) * rates$slope)
    out <- cbind(r[,1]+r[,2]+r[,3]+r[,6], r[,4]+r[,7], r[,5]+r[,8], r[,9])
    mu <- max(out)
    K <- qpois(1-1e-13, mu)
    diag_prob <- 1 - out / mu
    jump <- r[,1:5] / mu
    mass <- dpois(0:K, mu)
    integral <- ppois(0:K, mu, lower.tail = FALSE) / mu
    step <- p
    p <- mass[1] * step
    years <- years + integral[1] * step
    for (k in seq_len(K)) {
      nxt <- step * diag_prob
      nxt[,2] <- nxt[,2] + step[,1] * jump[,1]
      nxt[,3] <- nxt[,3] + step[,1] * jump[,2]
      nxt[,4] <- nxt[,4] + step[,1] * jump[,3] + step[,2] * jump[,4] + step[,3] * jump[,5]
      p <- p + mass[k+1] * nxt
      years <- years + integral[k+1] * nxt
      step <- nxt
    }
  }
  stopifnot(!(min(years) < 0), !(max(rowSums(years)) > 100 - start + 1e-8))
  colnames(years) <- c("S0", "S1a", "S1b", "S2")
  cbind(years, single = rowSums(years[,2:3]), cmm_free = rowSums(years[,1:3]),
        total = rowSums(years))
}

ms_life <- function(d, B = 300L) {
  obs <- ms_intervals(d)
  levels <- sort(unique(d$mau_pheno4))
  profiles <- expand.grid(sex = sort(unique(d$sex)), cohort = sort(unique(d$cohort)),
                          phenotype = levels, stringsAsFactors = FALSE)
  rates <- ms_rates(obs, profiles, B)
  regions <- ifelse(d$region %in% c("North America","Latin America"), "Americas", d$region)
  groups <- list(Overall = rep(TRUE,nrow(d)), Women = d$sex == "0_Female",
                 Men = d$sex == "1_Male", Asia = regions == "Asia",
                 Europe = regions == "Europe", Americas = regions == "Americas")
  # Each contrast uses one fixed baseline distribution of cohort and sex.
  target <- expand.grid(group = names(groups), level = 0:3, stringsAsFactors = FALSE)
  counts <- vapply(groups, sum, 0)
  key <- paste(d$cohort, d$sex)
  weights <- vapply(seq_len(nrow(target)), function(j) {
    tt <- target[j,]
    k <- which(profiles$phenotype == levels[tt$level+1])
    index <- match(key[groups[[tt$group]]], paste(profiles$cohort[k], profiles$sex[k]))
    w <- numeric(nrow(profiles))
    w[k] <- tabulate(index, nbins = length(k)) / length(index)
    w
  }, numeric(nrow(profiles)))
  stopifnot(all(abs(colSums(weights) - 1) < 1e-10))
  one <- function(start) {
    sims <- ms_expectancy(rates,start)
    summ <- data.frame(target, age = start, n_reference = unname(counts[target$group]), B)
    for (term in colnames(sims)) {
      Y <- matrix(sims[,term], nrow = B+1L) %*% weights
      ci <- apply(Y[-1,,drop = FALSE], 2, quantile, probs = c(.025,.975))
      summ[[term]] <- unname(Y[1,])
      summ[[paste0(term,"_lo")]] <- ci[1,]
      summ[[paste0(term,"_hi")]] <- ci[2,]
      if (term == "cmm_free") {
        delta <- Y[,target$level==0] - Y[,target$level==3]
        limits <- apply(delta[-1,], 2, quantile, probs = c(.025,.975))
        std <- apply(delta[-1,], 2, sd)
        loss <- data.frame(group = names(groups), age = start, lost = delta[1,],
                           lo = limits[1,], hi = limits[2,], se = std, B,
                           p = 2*pnorm(-abs(delta[1,]/std)), row.names = NULL)
      }
    }
    list(life = summ, loss = loss)
  }
  x <- lapply(c(50L,60L,70L), one)
  list(life = rbindlist(lapply(x, "[[", "life")),
       loss = rbindlist(lapply(x, "[[", "loss")), schedules = rates$coefs,
       risk_time = obs[, .(person_years = sum(py), diabetes = sum(diabetes),
                           cvd = sum(cvd), cmm = sum(cmm), deaths = sum(death)), by = state])
}

run_multistate <- function() {
  set.seed(20261228L)
  d <- get_dt("POOLED_7COHORTS_LONG_S0.csv")
  d[, first := as.integer(substr(first_transition_type, 1, 1))]
  core <- get_dt("MARKOV_PANEL_4STATE_CORE.csv")
  panel <- get_dt("MARKOV_PANEL_4STATE_ALL7.csv")
  visits <- ms_audit(d, panel, core)
  selection <- ms_selection(d, panel)
  rm(panel)
  cat("Disease histories reconciled for 106330 adults and 430299 examinations.\n")
  causes <- ms_cox(d)
  linked <- ms_followup(d[death_linkage == 1])
  mortality <- linked[, .(n = .N, deaths = sum(death_flag),
                 death_before_cmm = sum(competing_cmm_status == 2),
                 death_after_cmm = sum(death_flag * event_cmm),
                 date_fallback = sum(fallback), fallback_after_cmm = sum(fallback * event_cmm),
                 events = sum(event_cmm), n_after_cmm = sum(end > time_cmm),
                 py_after_cmm = sum(end - time_cmm)), by = cohort]
  cat("Verified mortality follow-up for", nrow(linked), "participants with",
      sum(mortality$py_after_cmm), "person-years after CMM.\n")
  life <- ms_life(linked)
  cat("Five-state age-specific life tables completed with 300 bootstrap samples.\n")
  # Check the influence of the cohort with the lowest recorded mortality.
  excl <- ms_life(linked[cohort != "CHARLS"])
  marker <- c("rhgs_inv_sd", "mau_severe_binary", "severe_vs_ref")
  mm <- lapply(marker, function(ex) ms_panel(core, ex))
  models <- lapply(setNames(names(mm[[1]]), names(mm[[1]])),
                   function(k) rbindlist(lapply(mm, "[[", k)))
  methods <- list(
    cox = paste("Cohort-stratified Efron hazards adjusted for age, sex, education,",
                "marital status, smoking and hypertension at entry. Follow-up to first",
                "detected transition. Secondary transitions use duration since first",
                "diagnosis or delayed entry on the time-since-baseline scale."),
    contrasts = paste("Subject-level stacked score sandwich covariance. Phenotype",
                      "levels 1 through 3 versus level 0. Continuous exposures per SD.",
                      "Ratios compare 1 versus 2 and 5 versus 4."),
    within_bmi = paste("Transition 0 is incident CMM. Reset and forward clocks are",
                       "identical for transitions 1 through 3. The high-BMI grip contrast",
                       "subtracts level 1 from level 3 on the log hazard scale.",
                       "Contrast and pathway differences use paired participant dfbeta",
                       "vectors aligned to the full S0 population with zeros outside risk sets."),
    joint_continuous = paste("Within cohort and sex, grip deficit is the negative standardized",
                       "residual of grip in kg regressed on age. Linear models include both",
                       "grip deficit and standardized BMI. Nonlinear models use natural splines",
                       "with 3 df each for grip deficit and raw BMI. Likelihood ratio tests",
                       "compare spline grip to absent and linear grip with the same BMI spline.",
                       "Spline HR compares +1 versus 0 SD grip deficit at fixed BMI."),
    selection = paste("Stage 2 requires positive follow-up time after first CMD detection.",
                      "Non-entry counts prioritize recorded deaths, then detection at the",
                      "participant's last exam, then other censoring. Unknown mortality",
                      "linkage is reported separately. Some entrants accrue only time to",
                      "death after onset. Within each pathway, SMD equals the entrant mean",
                      "minus the non-entrant mean divided by the root mean of both variances."),
    cohort_waves = paste("Visit intervals pool consecutive examination gaps within participants",
                         "up to first CMM. Distinct numbered waves include baseline.",
                         "CHARLS wave 6 spans 2021 to 2023. Death-only participants",
                         "contribute to the full cohort counts but have no panel gap."),
    markov = paste("Interval-observed four-state Markov model with absorbing CMM.",
                   "Covariates include exposure, age per decade, male sex.",
                   "Occupation at age 60 at entry, equal weights for both sexes.",
                   "Severe binary compares level 3 with all others. Severe versus",
                   "reference uses only levels 0 and 3. Continuous levels denote SD."),
    mortality = paste("Follow-up restored from original disease waves after first CMM.",
                      "A recorded death after the last examination uses the reported year.",
                      "For undated or discordant deaths, time equals last contact plus",
                      "half a year. Mortality coverage may differ across cohorts."),
    life = paste("Separate annual Poisson log rates for five disease transitions.",
                 "Death rate varies by state and state-specific attained age gradient.",
                 "All schedules adjust for cohort, sex and phenotype. Rates are constant",
                 "within each attained year. Continuous-time occupation integrated by",
                 "uniformization to age 100, starting healthy. Estimates extrapolate",
                 "beyond observed follow-up and describe the observed cohort mix."),
    standardization = paste("Within each group the same joint cohort and sex weights",
                            "apply to all phenotypes. Israel is in Asia. Americas combines",
                            "North and Latin America. Years lost equal level 0 minus level 3."),
    uncertainty = paste("300 multivariate normal parametric coefficient draws using",
                        "model covariance within each schedule and independent transition",
                        "scores. Percentile limits. Two-sided normal tests for loss",
                        "use the bootstrap standard error. The sensitivity excludes CHARLS."))
  c(causes, selection, models, life, list(mortality = mortality, panel_counts = visits,
     loss_excluding_charls = excl$loss, bootstrap_B = 300L, methods = methods))
}
