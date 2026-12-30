# Common local data access and numeric conventions
stopifnot(!(getRversion() < "4.4.0"))
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})
setDTthreads(2L)
options(stringsAsFactors = FALSE, width = 120, digits = 9)
study_seed <- 20261228L
set.seed(study_seed)
get_dt <- function(file) fread(file.path("data_clean", file),
                              na.strings = c("", "NA", "NaN"), encoding = "UTF-8")
sha <- function(path) digest::digest(file = path, algo = "sha256")
timestamp <- function() format(Sys.time(), tz = "UTC", format = "%Y-%m-%dT%H:%M:%SZ")
check_input <- function() {
  name <- "POOLED_7COHORTS_LONG_S0.csv"
  file <- file.path("data_clean", name)
  observed <- sha(file)
  cat(timestamp(), file, "SHA-256", observed, "\n")
  registry <- "results/cleaning_11cohorts_summary.json"
  if (file.exists(registry)) {
    clean <- jsonlite::read_json(registry)
    expected <- clean$files[["POOLED_7COHORTS_LONG_S0.csv"]]$sha256
    stopifnot(identical(observed, expected))
  }
  observed
}

verify_registry <- function() {
  registry <- "results/cleaning_11cohorts_summary.json"
  stopifnot(file.exists(registry))
  clean <- jsonlite::read_json(registry)
  csv <- list.files("data_clean", pattern="[.]csv$", full.names=TRUE)
  raw <- c(Sys.glob("data_raw/*/extract.csv"), Sys.glob("data_raw/UKHLS*/SN*.csv"))
  raw <- chartr("\\", "/", raw)
  registered <- c(setNames(vapply(clean$files, function(x) x$sha256, ""),
                           file.path("data_clean", names(clean$files))),
                  unlist(clean$inputs_sha256, use.names=TRUE))
  stopifnot(length(csv)==15L, length(raw)==30L, !anyDuplicated(names(registered)),
            setequal(c(csv, raw), names(registered)),
            all(grepl("^[[:xdigit:]]{64}$", registered)))
  hashes <- vapply(names(registered), sha, "")
  if (any(hashes != registered))
    stop("Manifest mismatch for ", paste(names(registered)[hashes != registered], collapse=", "))
  cat(timestamp(), length(hashes), "clean and raw source hashes verified.\n")
  hashes
}

worker_count <- function(limit) {
  default <- parallel::detectCores(logical=FALSE)
  if (is.na(default)) default <- 1L
  n <- as.integer(Sys.getenv("MAU_WORKERS", unset=as.character(default)))
  stopifnot(is.finite(n), n > 0L)
  min(n, limit)
}
