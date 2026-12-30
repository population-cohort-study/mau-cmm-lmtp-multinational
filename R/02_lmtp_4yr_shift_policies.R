# Two treatment visits four years apart, with variable and fixed follow-up.
policy_data <- function() {
  x <- get_dt("LMTP_5COHORTS_4YR_WIDE.csv")
  stopifnot(nrow(x) == 90040L, sum(x$S0_at_T0) == 69874L,
            !anyDuplicated(x$person_id), all(x$t1_year - x$t0_year == 4))
  long <- get_dt("POOLED_7COHORTS_LONG_S0.csv")[, .(person_id, cohort, t0_year, time_cmm, event_cmm)]
  stopifnot(!anyDuplicated(long$person_id), !anyNA(long), all(long$time_cmm > 0))
  # Update in place to preserve the original order used in five-fold estimation.
  x[long, on = "person_id", ":="(time_cmm = i.time_cmm, event_cmm = i.event_cmm,
    long_cohort = i.cohort, long_year = i.t0_year)]
  stopifnot(x[!is.na(time_cmm), all(S0_at_T0 == 1 & cohort == long_cohort & t0_year == long_year)])
  x[, C1 := as.integer(censor_t1 == 0 & !is.na(rhgs_t1) & !is.na(smoke_t1) &
                        !is.na(htn_t1) & !is.na(bmi_t1))]
  x[, C1_reduced := as.integer(censor_t1 == 0 & !is.na(rhgs_t1) & !is.na(bmi_t1))]
  x[, C2_cmm := as.integer(C1 == 1 & censor_y == 0 & !is.na(incident_cmm_post_t1))]
  x[, Y_cmm := ifelse(C2_cmm == 1, as.numeric(incident_cmm_post_t1), NA_real_)]
  x[, C2_cmd := as.integer(C1 == 1 & censor_cmd == 0 & !is.na(incident_cmd_post_t1))]
  x[, Y_cmd := ifelse(C2_cmd == 1, as.numeric(incident_cmd_post_t1), NA_real_)]
  x[, early_wide := !is.na(CMM_free_at_T1) & CMM_free_at_T1 == 0]
  x[, early_8 := early_wide | (!is.na(event_cmm) & event_cmm == 1 & !(time_cmm > 4))]
  x[, Y_cum_cmm := fifelse(early_8, 1, incident_cmm_post_t1)]
  x[, y_8 := as.integer(early_8 | (!is.na(event_cmm) & event_cmm == 1 & !(time_cmm > 8)))]
  stopifnot(x[S0_at_T0 == 1 & C1_reduced == 1,
              all(!is.na(time_cmm) & early_wide == (event_cmm == 1 & !(time_cmm > 4)))])
  thresholds <- x[S0_at_T0 == 1, .(s0_n = .N, median_rhgs = median(rhgs_t0),
    q99_rhgs = as.numeric(quantile(rhgs_t0, 0.99))), by = .(cohort, sex)]
  x[thresholds, on = .(cohort, sex), ":="(cap = i.q99_rhgs, med = i.median_rhgs)]
  x[, ":="(Region = region, Sex = ifelse(sex == "0_Female", "Women", "Men"),
           Age = ifelse(age < 65, "<65", "65+"), Hypertension = ifelse(htn_t0 == 1, "Yes", "No"),
           Cohort = cohort)]
  list(x = x, thresholds = thresholds)
}

policy_flow <- function(x) {
  supported <- c("CHARLS", "ELSA", "KLOSA")
  cohorts <- c(supported, "HRS", "SHARE")
  sets <- c(setNames(as.list(cohorts), cohorts),
            list("3_Cohort_Supported_Total" = supported, "5_Cohort_Total" = cohorts))
  out <- rbindlist(lapply(names(sets), function(label) {
    all_t0 <- x[cohort %in% sets[[label]]]
    s <- all_t0[S0_at_T0 == 1]
    s[, ":="(
      early_strict = early_8 & (cohort %in% supported | C1 == 1),
      c1_cum = C1 == 1 | (early_8 & cohort %in% supported),
      c1_base_cum = C1_reduced == 1 | early_8
    )]
    s[, ":="(
      final_strict = early_strict | (C1 == 1 & censor_y == 0 & !is.na(incident_cmm_post_t1)),
      final_baseline = early_8 | (C1_reduced == 1 & censor_y == 0 & !is.na(incident_cmm_post_t1)),
      final_strict_t1grip = C1 == 1 & (early_wide | (censor_y == 0 & !is.na(incident_cmm_post_t1))),
      final_baseline_t1grip = C1_reduced == 1 & (early_wide | (censor_y == 0 & !is.na(incident_cmm_post_t1)))
    )]
    years <- s[final_baseline == TRUE, time_cmm]
    years_strict <- s[final_strict == TRUE, time_cmm]
    stopifnot(!anyNA(years_strict))
    q_strict <- if (length(years_strict) > 0) {
      quantile(years_strict, c(.25, .5, .75), names = FALSE)
    } else rep(NA_real_, 3)
    stopifnot(!anyNA(years), s[is.na(time_cmm), all(C1_reduced == 0 & !early_8)])
    q <- quantile(years, c(.25, .5, .75, 1), names = FALSE)
    s[, .(cohort = label, t0_all_cmm_free = nrow(all_t0), t0_s0 = .N,
      in_cox_long_s0 = sum(!is.na(time_cmm)),
      t0_only_attrition_retained_for_C1 = sum(is.na(time_cmm)),
      cmm_by_t1 = sum(early_8), cmm_by_t1_wide = sum(early_wide),
      cmm_by_t1_with_t1_grip = sum(early_8 & C1_reduced == 1),
      cmm_by_t1_without_t1_grip = sum(early_8 & C1_reduced == 0),
      single_cmd_at_t1 = sum(state4_t1 %in% c(2, 3)),
      censored_before_t1 = sum(censor_t1 == 1 & !early_8),
      missing_t1_disease_state = sum(is.na(state4_t1) & !early_8),
      observed_t1_strict = sum(c1_cum), observed_t1_baseline = sum(c1_base_cum),
      observed_final_strict = sum(final_strict), observed_final_baseline = sum(final_baseline),
      events_strict = sum(Y_cum_cmm[final_strict]), events_baseline = sum(Y_cum_cmm[final_baseline]),
      observed_final_strict_t1grip = sum(final_strict_t1grip),
      observed_final_baseline_t1grip = sum(final_baseline_t1grip),
      events_strict_t1grip = sum(fifelse(early_wide, 1, incident_cmm_post_t1)[final_strict_t1grip]),
      events_baseline_t1grip = sum(fifelse(early_wide, 1, incident_cmm_post_t1)[final_baseline_t1grip]),
      followup_years_median = q[2], followup_years_q1 = q[1], followup_years_q3 = q[3],
      followup_years_max = q[4], followup_strict_median = q_strict[2],
      followup_strict_q1 = q_strict[1], followup_strict_q3 = q_strict[3])]
  }))
  stopifnot(out[cohort == "3_Cohort_Supported_Total",
      in_cox_long_s0 == 22273L & t0_only_attrition_retained_for_C1 == 1791L & t0_s0 == 24064L &
      cmm_by_t1 == 155L & observed_t1_strict == 17042L & observed_final_strict == 15513L & events_strict == 952L &
      observed_final_strict_t1grip == 15470L & events_strict_t1grip == 909L],
    out[cohort == "5_Cohort_Total", t0_s0 == 69874L & cmm_by_t1 == 633L &
      observed_t1_baseline == 44977L & observed_final_baseline == 40091L & events_baseline == 2406L &
      observed_final_baseline_t1grip == 39937L & events_baseline_t1grip == 2252L],
    all(out$t0_s0 == out$in_cox_long_s0 + out$t0_only_attrition_retained_for_C1))
  as.data.frame(out)
}

policy_design <- function(x, model, endpoint, population, group, stratum, shift_mode = "natural_above_cap") {
  if (population == "S0") x <- x[S0_at_T0 == 1]
  if (group != "Overall") x <- x[x[[group]] == stratum]
  if (endpoint == "landmark_cmm") x <- x[CMM_free_at_T1 == 1]
  if (endpoint == "landmark_cmd") x <- x[state4_t1 == 1]
  if (model == "strict_supported") x <- x[cohort %in% c("CHARLS", "ELSA", "KLOSA")]
  strict <- model != "baseline_covariates"
  cumulative <- endpoint %in% c("cumulative_cmm", "cumulative_cmm_8yr")
  cmd <- endpoint %in% c("post_cmd", "landmark_cmd")
  obs1 <- if (strict) x$C1 else x$C1_reduced
  obs2 <- if (cmd) {
    if (strict) x$C2_cmd else as.integer(obs1 == 1 & x$censor_cmd == 0 & !is.na(x$incident_cmd_post_t1))
  } else {
    if (strict) x$C2_cmm else as.integer(obs1 == 1 & x$censor_y == 0 & !is.na(x$incident_cmm_post_t1))
  }
  y <- if (cmd) x$incident_cmd_post_t1 else x$incident_cmm_post_t1
  early <- rep(FALSE, nrow(x))
  if (cumulative) {
    # Known early CMM by year 4 is absorbing; year-4 dynamometry is not required to confirm an occurred event.
    if (shift_mode == "t1_exam_required") {
      early <- x$early_wide
      obs2 <- as.integer(obs2 == 1 | (obs1 == 1 & early))
      y <- fifelse(early, 1, x$incident_cmm_post_t1)
    } else {
      obs1_exam <- obs1
      early <- if (strict) (x$early_8 & (x$cohort %in% c("CHARLS", "ELSA", "KLOSA") | obs1_exam == 1)) else x$early_8
      obs1 <- as.integer(obs1_exam == 1 | early)
      obs2 <- as.integer(obs2 == 1 | early)
      y <- x$Y_cum_cmm
      if (endpoint == "cumulative_cmm_8yr") {
        stopifnot(population == "S0")
        obs2_8 <- as.integer(early | (obs1_exam == 1 & !is.na(x$time_cmm) &
          ((x$event_cmm == 1 & !(x$time_cmm > 8)) | !(x$time_cmm < 8))))
        obs2 <- obs2_8
        y <- x$y_8
      }
    }
  }
  stopifnot(all(!(obs2 > obs1)), all(is.finite(x$rhgs_t1[obs1 == 1 & (!cumulative | !early)])),
            all(is.finite(y[obs2 == 1])))
  # Use the same contrasts within subgroups, omitting locally constant terms.
  w <- model.matrix(~ cohort + sex + age + educ_level + married,
    data = transform(as.data.frame(x), cohort = factor(cohort, levels = c("CHARLS", "ELSA", "HRS", "KLOSA", "SHARE")),
      sex = factor(sex, levels = c("0_Female", "1_Male"))))[, -1, drop = FALSE]
  w <- w[, apply(w, 2, function(a) min(a) < max(a)), drop = FALSE]
  w <- w[, sort(qr(cbind(1, w))$pivot[seq_len(qr(cbind(1, w))$rank)][-1] - 1L), drop = FALSE]
  tv <- list(c("smoke_t0", "htn_t0"), if (strict) c("smoke_t1", "htn_t1") else NULL)
  if (group == "Hypertension") tv[[1]] <- "smoke_t0"
  nodes <- c("rhgs_t0", "rhgs_t1", unlist(tv))
  d <- data.frame(w, x[, ..nodes], C1 = obs1, C2 = obs2, Y = ifelse(obs2 == 1, y, NA_real_))
  if (cumulative) d$Y1 <- ifelse(obs1 == 1, as.numeric(early), NA_real_)
  key <- data.frame(model, endpoint, population, group, stratum, shift_mode, n = nrow(d), observed_t1 = sum(obs1),
                    observed = sum(obs2), events = sum(d$Y, na.rm = TRUE))
  list(data = d, baseline = colnames(w), tv = tv, cap = x$cap, med = x$med, key = key,
       survival = cumulative)
}

policy_shift <- function(a, cap_vec, med, policy, shift_mode) {
  delta <- switch(policy, "+10%" = .10, "+20%" = .20, Targeted = .15, stop("Unknown policy"))
  boundary <- if (policy == "Targeted") med else cap_vec
  proposed <- a * (1 + delta)
  switch(shift_mode,
    natural_above_cap = ifelse(a < boundary & !(proposed > boundary), proposed, a),
    t1_exam_required = ifelse(a < boundary & !(proposed > boundary), proposed, a),
    smooth_taper = ifelse(a < boundary, a + delta * a * (1 - a / boundary), a),
    capped_p99 = if (policy == "Targeted") ifelse(a < med, pmin(proposed, med), a)
                 else pmin(proposed, cap_vec),
    stop("Unknown shift mode"))
}

policy_fit <- function(design, policy) {
  d <- design$data
  shift <- if (policy != "Natural") function(data, trt) {
    policy_shift(data[[trt]], design$cap, design$med, policy, design$key$shift_mode)
  }
  set.seed(20261228L)
  fit <- lmtp::lmtp_tmle(data = d, trt = c("rhgs_t0", "rhgs_t1"),
    outcome = if (design$survival) c("Y1", "Y") else "Y",
    outcome_type = if (design$survival) "survival" else "binomial",
    baseline = design$baseline, time_vary = design$tv, cens = c("C1", "C2"),
    shift = shift, mtp = TRUE, learners_outcome = c("SL.mean", "SL.glm"),
    learners_trt = c("SL.mean", "SL.glm"), folds = 5L,
    control = lmtp::lmtp_control(.learners_outcome_folds = 2L, .learners_trt_folds = 2L))
  # Convert survival and its uncentered influence curve into cumulative risk.
  if (design$survival) {
    z <- fit$estimate
    fit$estimate <- ife::ife(1 - z@x, 1 - z@eif, z@weights, z@id)
  }
  # A CMM event at T1 is absorbing. Its terminal IPW uses only the first ratio.
  use <- d$C2 == 1
  r <- fit$density_ratios[use, , drop = FALSE]
  weights <- r[, 1] * r[, 2]
  if (design$survival) {
    early <- d$Y1[use] == 1
    weights[early] <- r[early, 1]
  }
  stopifnot(all(is.finite(weights)), all(!(weights < 0)), sum(weights) > 0)
  q <- quantile(weights, c(0, .25, .5, .75, .95, .99, 1), names = FALSE)
  weight_summary <- data.frame(design$key, policy, min_w = q[1], p25_w = q[2], median_w = q[3],
    p75_w = q[4], p95_w = q[5], p99_w = q[6], max_w = q[7],
    effective_n = sum(weights)^2 / sum(weights^2), truncated_n = sum(weights > q[6]),
    ipw_risk = weighted.mean(d$Y[use], weights),
    truncated_p99_risk = weighted.mean(d$Y[use], pmin(weights, q[6])))
  stat <- ife::tidy(fit$estimate)
  risk <- data.frame(design$key, policy, risk = stat$estimate, se = stat$std.error,
    lower = stat$conf.low, upper = stat$conf.high,
    effective_n = sum(weights)^2 / sum(weights^2), max_weight = max(weights))
  stopifnot(all(is.finite(risk[, c("risk", "se", "lower", "upper", "effective_n", "max_weight")] |> as.matrix())))
  fit[c("fits_m", "fits_r", "outcome_reg", "density_ratios")] <- NULL
  list(fit = fit, risk = risk, weight_summary = weight_summary)
}

policy_tasks <- function() {
  overall <- expand.grid(model = c("baseline_covariates", "strict"),
    endpoint = c("cumulative_cmm", "post_cmd", "post_cmm"),
    population = c("S0", "All"), group = "Overall", stratum = "Overall", stringsAsFactors = FALSE)
  landmark <- expand.grid(model = c("strict"), endpoint = c("landmark_cmm", "landmark_cmd"),
    population = "S0", group = "Overall", stratum = "Overall", stringsAsFactors = FALSE)
  subgroup <- function(group, levels, model = "baseline_covariates") {
    data.frame(model, endpoint = "cumulative_cmm", population = "S0", group, stratum = levels)
  }
  primary <- rbind(overall, landmark,
    subgroup("Overall", "Overall", "strict_supported"),
    subgroup("Region", c("Asia", "Europe", "North America")),
    subgroup("Sex", c("Women", "Men")), subgroup("Age", c("<65", "65+")),
    subgroup("Hypertension", c("No", "Yes")),
    subgroup("Cohort", c("CHARLS", "ELSA", "HRS", "KLOSA", "SHARE")),
    subgroup("Region", c("Asia", "Europe"), "strict"),
    subgroup("Cohort", c("CHARLS", "ELSA", "KLOSA"), "strict"))
  primary$shift_mode <- "natural_above_cap"
  pair <- subset(primary, model != "strict" & group == "Overall" & population == "S0" &
    endpoint == "cumulative_cmm")
  rbind(primary, transform(pair, endpoint = "cumulative_cmm_8yr"),
        transform(pair, shift_mode = "smooth_taper"), transform(pair, shift_mode = "capped_p99"),
        transform(pair, shift_mode = "t1_exam_required"))
}

policy_estimates <- function(design) {
  policies <- c("Natural", "+10%", "+20%", "Targeted")
  warnings <- character()
  fits <- lapply(policies, function(pol) {
    withCallingHandlers(policy_fit(design, pol), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  })
  contrasts <- lapply(seq.int(2, 4), function(i) {
    rd <- lmtp::lmtp_contrast(fits[[i]]$fit, ref = fits[[1]]$fit, type = "additive")$estimates
    rr <- lmtp::lmtp_contrast(fits[[i]]$fit, ref = fits[[1]]$fit, type = "rr")$estimates
    natural_risk <- fits[[1]]$risk$risk
    shifted_risk <- fits[[i]]$risk$risk
    arr <- natural_risk - shifted_risk
    stopifnot(abs(arr + rd$estimate) < 1e-10, abs(shifted_risk / natural_risk - rr$estimate) < 1e-10)
    data.frame(design$key, policy = policies[i], natural_risk, shifted_risk, rd = -arr, rd_se = rd$std.error,
      rd_lower = rd$conf.low, rd_upper = rd$conf.high, p = rd$p.value,
      rr = rr$estimate, log_rr_se = rr$std.error, rr_lower = rr$conf.low, rr_upper = rr$conf.high,
      rr_p = rr$p.value, arr = arr, arr_lower = -rd$conf.high, arr_upper = -rd$conf.low,
      nns_raw = ifelse(arr > 0, 1 / arr, NA_real_), nns_ceil = ifelse(arr > 0, ceiling(1 / arr), NA_real_),
      nns = ifelse(arr == 0, NA_real_, 1 / arr), nns_direction = ifelse(arr > 0, "Benefit", ifelse(arr < 0, "Harm", "Null")),
      cases_per_100k = -1e5 * rd$estimate, lower_per_100k = -1e5 * rd$conf.high,
      upper_per_100k = -1e5 * rd$conf.low)
  })
  weight_summary <- do.call(rbind, lapply(fits, function(f) f$weight_summary))
  weight_summary$ipw_arr <- weight_summary$ipw_risk[1] - weight_summary$ipw_risk
  weight_summary$truncated_p99_arr <- weight_summary$truncated_p99_risk[1] - weight_summary$truncated_p99_risk
  warning_table <- sort(table(warnings), decreasing = TRUE)
  list(risks = do.call(rbind, lapply(fits, function(f) f$risk)), contrasts = do.call(rbind, contrasts),
       weight_summary = weight_summary,
       messages = if (length(warnings)) data.frame(design$key, message = names(warning_table),
         count = as.integer(warning_table)) else NULL)
}

policy_job <- function(j) {
  s <- policy_tasks()[j, ]
  design <- do.call(policy_design, c(list(x = policy_input), as.list(s)))
  start <- timestamp()
  result <- policy_estimates(design)
  end <- timestamp()
  result$duration <- data.frame(design$key, start, end)
  if (nzchar(Sys.getenv("POLICY_CHECKPOINT_DIR"))) {
    saveRDS(result, file.path(Sys.getenv("POLICY_CHECKPOINT_DIR"), sprintf("fit_%02d.rds", j)))
  }
  result
}

run_lmtp <- function() {
  cat(timestamp(), "LMTP version", as.character(packageVersion("lmtp")), "\n")
  print(formals(lmtp::lmtp_tmle))
  input <- policy_data()
  x <- input$x
  flow <- policy_flow(x)
  print(flow)
  set.seed(20261228L)
  subset <- x[sample(which(x$S0_at_T0 == 1 & x$cohort %in% c("CHARLS", "ELSA", "KLOSA")), 500)]
  pilot <- policy_estimates(policy_design(subset, "strict", "cumulative_cmm", "S0", "Overall", "Overall"))
  stopifnot(nrow(pilot$risks) == 4L, all(is.finite(pilot$contrasts$p)))
  cat(timestamp(), "500-person implementation check passed. Four policies, five folds.\n")
  print(pilot$messages)
  support <- x[, .(n = .N, smoke_t1_recorded = sum(!is.na(smoke_t1)),
    htn_t1_recorded = sum(!is.na(htn_t1)), strict_observed_t1 = sum(C1),
    baseline_covariates_observed_t1 = sum(C1_reduced),
    known_early_cmm = sum(CMM_free_at_T1 == 0, na.rm = TRUE),
    observed_early_cmm = sum(CMM_free_at_T1 == 0 & C1 == 1, na.rm = TRUE),
    observed_post_cmm = sum(C2_cmm), observed_post_cmd = sum(C2_cmd),
    final_cmm_cases = sum(Y_cum_cmm == 1 & C1 == 1, na.rm = TRUE),
    above_cap_t0 = sum(rhgs_t0 > cap), above_cap_t1 = sum(rhgs_t1 > cap & C1_reduced == 1, na.rm = TRUE)),
    by = .(cohort, S0_at_T0)]
  print(support)
  jobs <- policy_tasks()
  cat(timestamp(), nrow(jobs), "analysis sets. Four policies per set.\n")
  cl <- parallel::makePSOCKcluster(worker_count(12L))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  invisible(parallel::clusterEvalQ(cl, {
    suppressWarnings(source("R/01_utils_and_setup.R"))
    source("R/02_lmtp_4yr_shift_policies.R")
    suppressWarnings({loadNamespace("lmtp");loadNamespace("future");loadNamespace("nnls")})
    setDTthreads(1L)
    policy_input <- policy_data()$x
    invisible(NULL)
  }))
  priority <- c(1, 15, 35:42, 7:12, 2:6, 13:14, 16:34)
  stopifnot(identical(sort(as.integer(priority)), seq_len(nrow(jobs))))
  results <- parallel::parLapplyLB(cl, priority, policy_job, chunk.size = 1L)[order(priority)]
  bind <- function(field) as.data.frame(rbindlist(lapply(results, "[[", field)))
  print(bind("duration"))
  print(bind("messages"))
  list(risks = bind("risks"), contrasts = bind("contrasts"), support = as.data.frame(support),
       flow = flow, weight_summary = bind("weight_summary"),
       thresholds = as.data.frame(input$thresholds), diagnostics = bind("messages"),
       methods = list(package = as.character(packageVersion("lmtp")), estimator = "lmtp_tmle",
         seed = 20261228, folds = 5L, inner_folds = 2L, learners = c("SL.mean", "SL.glm"),
         uncertainty = "Influence functions with matched folds. Two-sided tests of RD=0 and log RR=0.",
         interval = "RHGS at years 0 and 4. Cumulative CMM through the last assessment or through year 8 in the fixed-horizon analysis.",
         flow = "Follow-up uses matched time to CMM or censoring among observed outcomes for the baseline and updated covariate models separately. Disease counts include known T1 states even if treatment measurements are missing.",
         baseline = "Cohort, sex, age, education, marital status. Baseline smoking and hypertension at T0.",
         strict = "At T1 require uncensored disease assessment, RHGS, BMI, smoking and hypertension. Update smoking and hypertension.",
         strict_supported = "Primary updated model in CHARLS, ELSA and KLOSA with adequate T1 smoking and hypertension support.",
         baseline_covariates = "Primary five-cohort model omitting T1 smoking and hypertension, retaining T1 RHGS and BMI eligibility.",
         support = "HRS has no complete T1 records. SHARE has sparse complete records. Pooled strict estimates extrapolate and are not identified for all five cohorts.",
         censoring = "C1 and C2 equal one if observed. C2 cannot exceed C1. Cumulative models retain early events under C1 and exclude them from the T1 treatment risk set.",
         post = "Post-only models censor participants outside the T1 risk set. Landmark models condition on absence of that endpoint at T1.",
         cmd = "All post-CMD records among those with disease at T0 are missing by design. All-population post-CMD estimates are extrapolations.",
         shifts = "Raise RHGS by 10% or 20% with the cohort-sex baseline S0 p99 as boundary. Targeted policy uses 15% and the corresponding median.",
         natural_above_cap = "Primary piecewise invertible shift retains the natural value whenever the proposed shift exceeds the boundary.",
         smooth_taper = "Smooth on the open interval below the boundary. Multiply the increment by one minus RHGS divided by the boundary and leave higher values unchanged.",
         capped_p99 = "Legacy sensitivity caps shifted values at p99 even for natural values above p99. Targeted shifts cap only below-median values at the median.",
         reference = "Natural course under removal of censoring. NNS is reported for positive ARR only. The legacy nns column is the signed reciprocal.",
         diagnostics = "Terminal observed outcomes use cumulative density ratios through the event or last visit. Package trimming is 0.999. Compare normalized IPW with and without additional truncation at the within-policy 99th percentile of terminal weights."))
}
