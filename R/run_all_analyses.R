# Entry point. Run from the study root.
Sys.setenv(LANGUAGE="en")
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
options(warn=1)
for (dir in c("results/tables", "results/cache", "figures")) {
  dir.create(dir, recursive=TRUE, showWarnings=FALSE)
}
archive <- "results/cache"
folder <- "R"
logfile <- "results/analysis_execution.log"
resuming <- Sys.getenv("R_EXT_RESUME")=="yes"
transcript <- file(logfile,open=if(resuming) "at" else "wt",encoding="UTF-8")
sink(transcript,split=TRUE)
sink(transcript,type="message")
cat("Start:", format(Sys.time(),tz="UTC",format="%Y-%m-%dT%H:%M:%SZ"),"\n")
cat("Command: Rscript R/run_all_analyses.R\n")
cat("Seed: 20261228\n")
source(file.path(folder,"01_utils_and_setup.R"),encoding="UTF-8")
modules <- c(lmtp="02_lmtp_4yr_shift_policies.R",
             multistate="03_multistate_asymmetric_life_expectancy.R",
             mediation="04_dxa_biomarker_mediation.R",
             transport="05_external_transportability_and_sensitivities.R")
# Parallel processes keep package namespaces, random streams and messages separate.
compute_module <- function(job) {
  con <- file(job$log,open="wt",encoding="UTF-8")
  sink(con); sink(con,type="message")
  on.exit({sink(type="message");sink();close(con)})
  options(warn=1)
  tryCatch({
    source("R/01_utils_and_setup.R",encoding="UTF-8")
    cat(timestamp(),job$key,"started\n")
    source(job$script,encoding="UTF-8")
    ans <- do.call(paste0("run_",job$key),list())
    stopifnot(length(ans)>0,identical(job$hash,sha(job$script)))
    cat(timestamp(),job$key,"complete\n")
    saveRDS(list(signature=job$signature,result=ans),job$out)
    TRUE
  },error=function(e) {
    cat("Stopped:",conditionMessage(e),"\n")
    FALSE
  })
}
# Link each estimate to its own natural course and uncertainty limits.
policy_table4 <- function(a) {
  keys <- c("model","endpoint","population","group","stratum","shift_mode")
  selected <- as.data.table(a$contrasts)[population=="S0" & shift_mode=="natural_above_cap" &
    (((endpoint=="cumulative_cmm" | (endpoint=="cumulative_cmm_8yr" & policy=="+20%")) &
        group=="Overall" & model %in% c("strict_supported","baseline_covariates")) |
     (model=="baseline_covariates" & ((endpoint=="post_cmd" & group=="Overall" & policy!="Targeted") |
      (endpoint=="cumulative_cmm" & group %in% c("Age","Hypertension")))))]
  selected <- selected[order(match(stratum,c("Overall","<65","65+","No","Yes")),
                             endpoint=="cumulative_cmm_8yr",endpoint=="post_cmd",
                             model=="baseline_covariates",
                             match(policy,c("+10%","+20%","Targeted")))]
  risks <- as.data.table(a$risks)
  find_risk <- function(tab, by) match(do.call(paste,selected[,..by]),do.call(paste,tab[,..by]))
  ref <- risks[policy=="Natural"]
  ref <- ref[find_risk(ref,keys)]
  alt <- risks[find_risk(risks,c(keys,"policy"))]
  stopifnot(nrow(selected)==22L,all(ref$risk==selected$natural_risk),all(alt$risk==selected$shifted_risk))
  selected[,.(model,endpoint,population,group,stratum,shift_mode,policy,n,observed,events,
     natural_pct=100*natural_risk,natural_lo_pct=100*ref$lower,natural_hi_pct=100*ref$upper,
     shifted_pct=100*shifted_risk,shifted_lo_pct=100*alt$lower,shifted_hi_pct=100*alt$upper,
     arr_per_1000=1000*arr,arr_lo_per_1000=1000*arr_lower,arr_hi_per_1000=1000*arr_upper,
     rr,rr_lower,rr_upper,p,cases_per_100k,lower_per_100k,upper_per_100k,nns_ceil)]
}
fit_study <- function() {
  input <- check_input()
  registered <- verify_registry()
  hashes <- registered
  versions <- sapply(c("lmtp","SuperLearner","ife","msm","survival","cmprsk","mediation",
              "metafor","tmle","ggplot2","patchwork","cowplot","ragg","svglite","data.table",
              "dplyr","jsonlite","scales","viridis","RColorBrewer","gridExtra","digest","MASS"),
              function(pkg) as.character(packageVersion(pkg)))
  jobs <- lapply(names(modules),function(key) {
    script <- file.path(folder,modules[[key]])
    signature <- digest::digest(list(sha(script),sha(file.path(folder,"01_utils_and_setup.R")),
                                     hashes,versions,study_seed),algo="sha256")
    list(key=key,script=script,hash=sha(script),signature=signature,
         out=file.path(archive,paste0(key,"_run.rds")),log=file.path(archive,paste0(key,"_run.log")))
  })
  reuse <- vapply(jobs,function(job)
    Sys.getenv("R_EXT_RESUME")=="yes" && file.exists(job$out) && file.exists(job$log) &&
      identical(readRDS(job$out)$signature,job$signature),logical(1))
  if (any(reuse)) cat("Resuming verified fits:",names(modules)[reuse],"\n")
  if (!all(reuse)) {
    cat(timestamp(),"Starting model estimation:",names(modules)[!reuse],"\n")
    flush(transcript)
    cl <- parallel::makePSOCKcluster(sum(!reuse))
    ok <- tryCatch(parallel::parLapply(cl,jobs[!reuse],compute_module),
                   finally=parallel::stopCluster(cl))
  } else ok <- list(TRUE)
  for (job in jobs) cat(readLines(job$log,encoding="UTF-8"),sep="\n")
  if (!all(unlist(ok))) stop("One or more modules stopped")
  results <- setNames(lapply(jobs,function(j) readRDS(j$out)$result),names(modules))
  results$lmtp$table4 <- policy_table4(results$lmtp)
  source(file.path(folder,modules[["transport"]]),encoding="UTF-8")
  z <- as.data.table(results$multistate$cox)[exposure=="mau_pheno4" & clock=="reset" & level==3]
  transitions <- rbind(with(z[transition==1], evidence("S0 → S1a","HR",hr,lo,hi,!(events/n<.1))),
                       with(z[transition==5], evidence("S1b → S2","HR",hr,lo,hi,!(events/n<.1))))
  results$transport$evalues <- rbind(results$transport$evalues,transitions)
  for (key in names(results)) for (label in names(results[[key]])) {
    tab <- results[[key]][[label]]
    if (is.data.frame(tab) && nrow(tab)>0) {
      file <- paste0("results/tables/phase3_",key,"_",label,".csv")
      fwrite(tab,file,bom=FALSE)
    }
  }
  full <- c(list(input_sha256=input,hash_verified=TRUE,seed=study_seed,
                 source_sha256=as.list(registered),versions=as.list(versions)),results)
  encoded <- jsonlite::toJSON(full,auto_unbox=TRUE,digits=NA,na="null",null="null",dataframe="rows")
  stopifnot(nchar(encoded,type="bytes")<8*1024^2,jsonlite::validate(encoded))
  writeBin(charToRaw(enc2utf8(encoded)),"results/numeric_results.json")
  cat(timestamp(),"Writing figures\n")
  source(file.path(folder,"06_publication_figures_400dpi.R"),encoding="UTF-8")
  render_suite(results)
  info <- capture.output({
    print(sessionInfo())
    print(Sys.info()[c("sysname","release","version","machine")])
    print(Sys.getenv(c("PROCESSOR_IDENTIFIER","NUMBER_OF_PROCESSORS")))
    print(extSoftVersion())
    lib <- unname(extSoftVersion()["BLAS"])
    if (!is.na(lib) && file.exists(lib)) cat("BLAS library:", basename(lib), "SHA-256", sha(lib), "\n")
    print(versions)
  })
  writeLines(info,"results/runtime_sessionInfo.txt",useBytes=TRUE)
  cat(timestamp(),"Figure and table export complete.\n")
}
code <- tryCatch({fit_study();0L},error=function(e) {cat("Error:",conditionMessage(e),"\n");1L})
cat("End:",timestamp(),"\n")
cat("Exit code:",code,"\n")
sink(type="message"); sink(); close(transcript)
quit(save="no",status=code)
