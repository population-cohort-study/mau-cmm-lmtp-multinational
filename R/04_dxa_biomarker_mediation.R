# DXA validation, survey estimates and risk-scale biomarker decomposition

dxa_concordance <- function(d, marker, anchor) {
  x <- d[[marker]]
  z <- d[[anchor]]
  age_sex <- model.matrix(~ age + sex, d)
  xres <- lm.fit(age_sex, x)$residuals
  zres <- lm.fit(age_sex, z)$residuals
  part <- cor(xres, zres)^2
  df <- nrow(d) - ncol(age_sex) - 1L
  partial_p <- pf(part * df / (1 - part), 1L, df, lower.tail = FALSE)
  pear <- cor.test(x, z)
  spe <- cor.test(x, z, method = "spearman", exact = FALSE)
  draws <- replicate(500L, {
    idx <- sample.int(length(x), replace = TRUE)
    e <- lm.fit(age_sex[idx, ], cbind(x[idx], z[idx]))$residuals
    c(cor(x[idx], z[idx], method = "spearman"), cor(e[, 1], e[, 2])^2)
  })
  limits <- apply(draws, 1, quantile, c(.025, .975))

  # The lower sex-specific quartile defines a relative anatomical threshold.
  cutoff <- ave(z, d$sex, FUN = function(v) quantile(v, 0.25, names = FALSE))
  low <- !(z > cutoff)
  score <- if (marker == "rhgs") -x else x
  case <- score[low]
  control <- score[!low]
  # Midrank placement values give the two independent DeLong components.
  place <- function(a, b) {
    (rank(c(a, b))[seq_along(a)] - rank(a)) / length(b)
  }
  v1 <- place(case, control)
  v0 <- 1 - place(control, case)
  auc <- mean(v1)
  auc_se <- sqrt(var(v1) / length(v1) + var(v0) / length(v0))
  stopifnot(abs(auc - mean(v0)) < 1e-10)
  estimates <- data.table(
    marker = marker, anchor = anchor, n = length(x), n_low = sum(low),
    pearson = unname(pear$estimate), pearson_lower = pear$conf.int[1],
    pearson_upper = pear$conf.int[2], pearson_p = pear$p.value,
    spearman = unname(spe$estimate), spearman_lower = limits[1, 1],
    spearman_upper = limits[2, 1], spearman_p = spe$p.value,
    spearman_log_p = log(2) + pt(-abs(unname(spe$estimate)) *
      sqrt((length(x) - 2) / (1 - unname(spe$estimate)^2)), length(x) - 2, log.p = TRUE),
    partial_r2 = part, partial_lower = limits[1, 2], partial_upper = limits[2, 2],
    p = partial_p, auc = auc, auc_se = auc_se,
    auc_lower = max(0, auc - qnorm(.975) * auc_se),
    auc_upper = min(1, auc + qnorm(.975) * auc_se),
    auc_p = 2 * pnorm(-abs(auc - 0.5) / auc_se)
  )
  cutoff_grid <- unique(quantile(score, seq(0, 1, .01), names = FALSE))
  curve <- data.table(marker = marker, anchor = anchor, cutoff = cutoff_grid,
                      sensitivity = vapply(cutoff_grid, function(v) mean(!(case < v)), 0),
                      specificity = vapply(cutoff_grid, function(v) mean(control < v), 0))
  list(estimates = estimates, curve = curve)
}

# Taylor variance of weighted logistic coefficients, with out-of-domain
# observations contributing zero scores to the full stratum-PSU structure.
dxa_design_fit <- function(x, y, weights, cluster, design) {
  w <- weights / mean(weights)
  fit <- glm.fit(x, y, weights = w, family = quasibinomial())
  stopifnot(fit$converged, fit$rank == ncol(x))
  mu <- fit$fitted.values
  bread <- solve(crossprod(x, x * (w * mu * (1 - mu))))
  score <- rowsum(x * (w * (y - mu)), cluster, reorder = FALSE)
  totals <- matrix(0, nrow(design), ncol(x))
  totals[match(rownames(score), design$unit), ] <- score
  groups <- split(seq_len(nrow(design)), design$SDMVSTRA)
  meat <- Reduce("+", lapply(groups, function(idx) {
    k <- length(idx)
    stopifnot(!(k < 2))
    k / (k - 1) * crossprod(scale(totals[idx, , drop = FALSE], scale = FALSE))
  }))
  vc <- bread %*% meat %*% bread
  c(beta = unname(fit$coefficients[2]), se = sqrt(vc[2, 2]),
    df = nrow(design) - length(groups))
}

dxa_models <- function(d, design, population, predictor) {
  d <- copy(d)
  d[, exposure := get(predictor)]
  summarise_fit <- function(outcome, model, beta, se, y, adjust, df = Inf) {
    crit <- qt(.975, df)
    data.table(
      sample = population, exposure = predictor, outcome = outcome, model = model,
      n = length(y), events = sum(y), adjustment = adjust,
      beta = as.numeric(beta), se = as.numeric(se),
      estimate = exp(beta), lower = exp(beta - crit * se), upper = exp(beta + crit * se),
      p = 2 * pt(-abs(beta / se), df)
    )
  }
  prev <- lapply(c("cmm_prev", "cmd_any_prev"), function(endpoint) {
    sub <- d[is.finite(get(endpoint))]
    adjust <- "age + sex + educ_level + factor(RIDRETH1) + cycle"
    x <- model.matrix(as.formula(paste("~ exposure +", adjust)), sub)
    y <- sub[[endpoint]]
    fit <- glm.fit(x, y, family = binomial())
    stopifnot(fit$converged, fit$rank == ncol(x))
    probs <- fit$fitted.values
    vc <- solve(crossprod(x, x * (probs * (1 - probs))))
    w <- dxa_design_fit(x, y, sub$wtmec4yr, sub$unit, design)
    rbind(
      summarise_fit(endpoint, "Logistic", fit$coefficients[2], sqrt(vc[2, 2]), y, adjust),
      summarise_fit(endpoint, "Survey", w["beta"], w["se"], y, adjust, w["df"])
    )
  })
  mort <- d[is.finite(time_mort_yr) & is.finite(mort_cvd_competing)]
  stopifnot(all(mort$event_cvd_mort == (mort$mort_cvd_competing == 1)))
  x <- model.matrix(~ exposure + age + sex, mort)[, -1, drop = FALSE]
  fg <- cmprsk::crr(mort$time_mort_yr, mort$mort_cvd_competing, cov1 = x,
                    failcode = 1, cencode = 0)
  stopifnot(fg$converged)
  cs <- survival::coxph(survival::Surv(time_mort_yr, event_cvd_mort) ~ exposure + age + sex,
                        data = mort, ties = "efron")
  rbind(rbindlist(prev),
        summarise_fit("event_cvd_mort", "Fine-Gray", fg$coef[1], sqrt(fg$var[1, 1]),
                      mort$event_cvd_mort, "age + sex"),
        summarise_fit("event_cvd_mort", "Cox", coef(cs)[1], sqrt(vcov(cs)[1, 1]),
                      mort$event_cvd_mort, "age + sex"))
}

# Non-intercept slopes have a weak normal penalty (SD 2.5) to regularize
# sparse cells in participant resamples. The same fit is used in every draw.
biomarker_glm <- function(x, y, t, w, start = NULL) {
  penalty <- c(0, rep(1 / 2.5^2, ncol(x) - 1L))
  if (is.null(start)) {
    intercept <- if (is.null(t)) qlogis(mean(y)) else log(sum(y) / sum(t))
    start <- c(intercept, numeric(ncol(x) - 1L))
  }
  b <- start
  for (iter in seq_len(60L)) {
    eta <- drop(x %*% b)
    if (is.null(t)) {
      mu <- plogis(eta)
      info <- w * mu * (1 - mu)
    } else {
      mu <- t * exp(eta)
      info <- w * mu
    }
    score <- drop(crossprod(x, w * (y - mu))) - b * penalty
    h <- crossprod(x, x * info)
    diag(h) <- diag(h) + penalty
    step <- solve(h, score)
    if (max(abs(step)) < 1e-7) return(b + step)
    b <- b + step / max(1, max(abs(drop(x %*% step))) / 2)
  }
  stop("Biomarker model did not converge")
}

biomarker_effects <- function(job, sims = 500L) {
  set.seed(job$seed)
  x <- job$x
  a <- x[, 2]
  m <- x[, 3]
  xm <- x[, -3, drop = FALSE]
  n <- nrow(x)
  # Linear mediator model with empirical, participant-specific residuals.
  # The outcome is prevalence, or five-year risk under constant hazards.
  initial <- biomarker_glm(x, job$y, job$t, rep(1, n))
  competing <- !is.null(job$other)
  if (competing) initial_other <- biomarker_glm(x, job$other, job$t, rep(1, n))
  decompose <- function(w, b, bc) {
    h <- crossprod(xm, xm * w)
    # Negligible stabilization for possible absent factor levels in a resample.
    diag(h) <- diag(h) + 1e-10
    diff_m <- solve(h, crossprod(xm, w * m))[2]
    baseline <- function(b) drop(x %*% b) - a * (b[2] + b[3] * diff_m)
    eta0 <- baseline(b)
    if (competing) other0 <- baseline(bc)
    risk <- function(trt, med) {
      lp <- eta0 + b[2] * trt + b[3] * med * diff_m
      if (is.null(job$t)) {
        prob <- plogis(lp)
      } else {
        rate <- exp(lp)
        if (competing) {
          other <- exp(other0 + bc[2] * trt + bc[3] * med * diff_m)
          prob <- -expm1(-5 * (rate + other)) * rate / (rate + other)
        } else {
          prob <- -expm1(-5 * rate)
        }
      }
      sum(w * prob) / n
    }
    r00 <- risk(0, 0)
    r01 <- risk(0, 1)
    r10 <- risk(1, 0)
    r11 <- risk(1, 1)
    acme <- (r01 - r00 + r11 - r10) / 2
    ade <- (r10 - r00 + r11 - r01) / 2
    total <- r11 - r00
    c(acme = acme, ade = ade, total = total, pm = acme / total)
  }
  point <- decompose(rep(1, n), initial, if (competing) initial_other else NULL)
  draws <- replicate(sims, {
    w <- tabulate(sample.int(n, n, replace = TRUE), nbins = n)
    b <- biomarker_glm(x, job$y, job$t, w, initial)
    bc <- if (competing) biomarker_glm(x, job$other, job$t, w, initial_other) else NULL
    decompose(w, b, bc)
  })
  stopifnot(all(is.finite(draws)), all(is.finite(point)),
            max(abs(draws[1, ] + draws[2, ] - draws[3, ])) < 1e-12)
  out <- as.list(job$metadata)
  out$bootstrap <- sims
  for (term in names(point)) {
    v <- draws[term, ]
    ci <- quantile(v, c(.025, .975), names = FALSE)
    out[[term]] <- unname(point[term])
    out[[paste0(term, "_se")]] <- sd(v)
    out[[paste0(term, "_lower")]] <- ci[1]
    out[[paste0(term, "_upper")]] <- ci[2]
    out[[paste0(term, "_p")]] <- min(1, 2 * (1 + min(sum(!(v < 0)), sum(!(v > 0)))) / (sims + 1))
  }
  out$pm_unstable <- !(out$total_lower > 0) && !(out$total_upper < 0)
  out
}

biomarker_jobs <- function() {
  vars <- list(CHARLS = c("eGDR" = "egdr", "TyG" = "tyg"),
               UKHLS = c("HbA1c" = "hba1c", "hs-CRP" = "hscrp"),
               NHANES = c("HOMA-IR" = "HOMA_IR", "eGDR" = "EGDR", "SII" = "SII"),
               KNHANES = c("HOMA-IR" = "HOMA_IR", "eGDR" = "eGDR",
                           "TyG" = "TyG", "CRP/HDL-C" = "CRP_HDL_C"))
  jobs <- list()
  for (study in names(vars)) {
    prospective <- study %in% c("CHARLS", "UKHLS")
    suffix <- if (prospective) "_long_s0.csv" else "_clean.csv"
    d <- get_dt(paste0(study, suffix))
    stopifnot(!anyDuplicated(d$person_id))
    outcomes <- if (prospective) c("event_cmm", "event_any_cmd") else c("cmm_prev", "cmd_any_prev")
    if (study == "NHANES") outcomes <- c(outcomes, "event_cvd_mort")
    adjust <- switch(study,
      NHANES = "age + sex + educ_level + factor(RIDRETH1) + cycle",
      KNHANES = "age + sex + educ_level + smoke_now",
      "age + sex + educ_level + married + smoke_now")
    w <- model.matrix(as.formula(paste("~", adjust)), d)[, -1, drop = FALSE]
    w[, "age"] <- (w[, "age"] - mean(w[, "age"])) / 10
    stopifnot(nrow(w) == nrow(d))
    for (med in names(vars[[study]])) {
      field <- vars[[study]][[med]]
      m <- d[[field]]
      log_scale <- med %in% c("hs-CRP", "HOMA-IR", "SII", "CRP/HDL-C")
      if (log_scale) m <- log(replace(m, !(m > 0), NA_real_))
      for (predictor in c("rhgs_inv_sd", "mau_severe_vs_ref")) {
        for (endpoint in outcomes) {
          time_var <- switch(endpoint, event_cmm = "time_cmm", event_any_cmd = "time_any_cmd",
                             event_cvd_mort = "time_mort_yr", NULL)
          a <- d[[predictor]]
          y <- d[[endpoint]]
          ok <- is.finite(a) & is.finite(m) & is.finite(y) & complete.cases(w)
          if (!is.null(time_var)) ok <- ok & is.finite(d[[time_var]]) & d[[time_var]] > 0
          x <- cbind(intercept = 1, exposure = a[ok], mediator = as.numeric(scale(m[ok])),
                     w[ok, , drop = FALSE])
          metadata <- list(
            cohort = study, mediator = med, field = field, log_scale = log_scale,
            exposure = predictor, outcome = endpoint, adjustment = adjust,
            scale = if (is.null(time_var)) "Prevalence" else "5-year risk",
            n = sum(ok), events = sum(y[ok]), n_biomarker = sum(is.finite(m))
          )
          jobs[[length(jobs) + 1L]] <- list(
            seed = 20261228L + length(jobs), x = x, y = y[ok], metadata = metadata,
            t = if (!is.null(time_var)) d[[time_var]][ok] else NULL,
            other = if (endpoint == "event_cvd_mort")
              as.integer(d$mort_cvd_competing[ok] == 2) else NULL
          )
        }
      }
    }
  }
  jobs
}

run_mediation <- function() {
  set.seed(20261228L)
  nh <- get_dt("NHANES_clean.csv")
  nh[, unit := paste(SDMVSTRA, SDMVPSU, sep = "-")]
  design <- unique(nh[, .(unit, SDMVSTRA)])
  dxa <- nh[is.finite(SVR) & is.finite(ALMI)]
  stopifnot(nrow(dxa) == 5472L, sum(nh$event_cvd_mort, na.rm = TRUE) == 255L,
            sum(is.finite(nh$time_mort_yr)) == 9647L)
  dxa[, svr_inv_sd := -as.numeric(scale(SVR))]
  dxa[, log_svr_inv_sd := -as.numeric(scale(log(SVR)))]
  checks <- list()
  for (marker in c("rhgs", "mau_deficit_sd")) {
    for (anchor in c("SVR", "ALMI")) {
      checks[[length(checks) + 1L]] <- dxa_concordance(dxa, marker, anchor)
    }
  }
  phenotypes <- dxa[, .(
    n = .N, svr = median(SVR), svr_q1 = quantile(SVR, .25), svr_q3 = quantile(SVR, .75),
    almi = median(ALMI), almi_q1 = quantile(ALMI, .25), almi_q3 = quantile(ALMI, .75),
    rhgs = median(rhgs), mau_deficit_sd = median(mau_deficit_sd)
  ), by = mau_pheno4][order(mau_pheno4)]
  cat("NHANES matched DXA sample", nrow(dxa), "with", sum(dxa$event_cvd_mort, na.rm = TRUE),
      "CVD deaths. Computing clinical estimates.\n")
  models <- rbind(dxa_models(dxa, design, "DXA", "svr_inv_sd"),
                  dxa_models(dxa, design, "DXA", "rhgs_inv_sd"),
                  dxa_models(nh, design, "Full", "rhgs_inv_sd"))
  sensitivity <- dxa_models(dxa, design, "DXA", "log_svr_inv_sd")
  jobs <- biomarker_jobs()
  stopifnot(length(jobs) == 50L)
  workers <- worker_count(6L)
  cat("Biomarker contrasts", length(jobs), "with 500 participant resamples each.\n")
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl, "biomarker_glm", envir = environment())
    effect_list <- parallel::parLapplyLB(cl, jobs, biomarker_effects, chunk.size = 1L)
  } else {
    effect_list <- lapply(jobs, biomarker_effects)
  }
  effects <- rbindlist(effect_list)
  stopifnot(nrow(effects) == 50L, all(effects$bootstrap == 500L))
  cat("Biomarker analyses completed. Total-effect intervals include zero in",
      sum(effects$pm_unstable), "contrasts.\n")
  list(
    dxa_validation = rbindlist(lapply(checks, "[[", "estimates")),
    dxa_roc = rbindlist(lapply(checks, "[[", "curve")),
    dxa_phenotypes = phenotypes, dxa_models = models, dxa_log_svr = sensitivity,
    mediation = effects,
    methods = list(
      validation = paste("Pearson and Spearman correlations, age- and sex-adjusted partial R-squared",
                         "with partial F test. AUC and DeLong limits for the sex-specific bottom",
                         "quartile of each DXA marker, using negative RHGS or the MAU deficit.",
                         "Spearman and partial R-squared limits use 500 participant resamples."),
      survey = paste("Domain-weighted logistic regression with wtmec4yr, Taylor linearization by",
                     "SDMVPSU nested in SDMVSTRA, design degrees of freedom",
                     nrow(design) - uniqueN(design$SDMVSTRA), "and no finite population correction.",
                     "One extreme high SVR yielded a near-zero fitted CMM probability.",
                     "A log-SVR sensitivity model assesses dependence on the raw scale."),
      mortality = paste("Cox and Fine-Gray models of cardiovascular death, other deaths coded 2.",
                        "Age and sex adjustment to limit parameters in the matched DXA sample."),
      decomposition = paste("Unweighted, mediator-specific complete records. Exposure from zero to one",
                            "in inverse RHGS SD or severe versus reference phenotype. Linear mediator model",
                            "with empirical residuals. Standardized logistic prevalence or exponential",
                            "five-year incidence, including the competing non-CVD mortality hazard in NHANES.",
                            "Outcome slopes use a weak normal penalty with SD 2.5, age in decades,",
                            "biomarker standardized after any log transformation."),
      inference = paste("ACME and ADE average the two exposure or mediator levels on the absolute risk scale.",
                        "PM equals ACME divided by total effect. Percentile intervals and two-sided bootstrap",
                        "sign probabilities with one-count correction use 500 resamples per analysis.",
                        "PM may exceed one or be negative. PM is unstable when the total interval spans zero."),
      interpretation = paste("Exploratory single-biomarker decompositions. Cross-sectional associations",
                             "do not establish temporal ordering. Causal interpretation would require",
                             "exchangeability, consistency, positivity, no exposure-induced mediator-outcome",
                             "confounding and adequately specified models, including independent censoring",
                             "for prospective analyses. Survey weights apply only to the specified logistic models.")
    )
  )
}
