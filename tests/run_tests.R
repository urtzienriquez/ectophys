# Regression tests: reruns every case of cases.R and compares with reference/.
#   Rscript tests/run_tests.R
# Outputs must agree to a relative tolerance of 1e-12 (a change of the code must not change
# any result unless intended); the parameter table must be identical; behaviour that never
# moves must give exactly the run without behaviour; the times of year-long runs are
# reported against the reference.
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_dir <- normalizePath(dirname(sub("^--file=", "", script)))
source(file.path(test_dir, "..", "r", "R", "ectophys.R"))
source(file.path(test_dir, "cases.R"))
reference <- readRDS(file.path(test_dir, "reference", "outputs.rds"))
cases <- test_cases()
tolerance <- 1e-12
failures <- character()
compare <- function(name, new, old) {
  if (!identical(names(new), names(old))) return("different columns")
  if (nrow(new) != nrow(old)) return(sprintf("%d rows instead of %d", nrow(new), nrow(old)))
  worst <- 0
  for (column in names(old)) {
    a <- new[[column]]; b <- old[[column]]
    if (!identical(is.na(a), is.na(b))) return(sprintf("missing values differ in %s", column))
    if (!is.numeric(b)) {
      if (!identical(a, b)) return(sprintf("values differ in %s", column))
      next
    }
    ok <- !is.na(b)
    if (any(ok)) {
      # equal values (infinite ones too, e.g. a soil that never limits uptake) differ by 0
      difference <- ifelse(a[ok] == b[ok], 0, abs(a[ok] - b[ok]) / pmax(abs(b[ok]), 1))
      worst <- max(worst, difference)
    }
  }
  if (worst > tolerance) sprintf("largest relative difference %.3g", worst) else ""
}
for (name in names(reference)) {
  if (is.null(cases[[name]])) { failures[name] <- "case missing"; next }
  out <- run_case(cases[[name]])
  message <- compare(name, as.data.frame(out), reference[[name]]$output)
  if (message == "" && !identical(attr(out, "info"), reference[[name]]$info)) message <- "run info differs"
  if (message != "") failures[name] <- message
}
# behaviour that never needs to move must give exactly the run without behaviour
# (the run without behaviour uses the surface environment built from the same microclimate)
still_case <- cases$lizard_year_never_moves
still <- as.data.frame(run_case(still_case))
plain_case <- still_case
plain_case$values$regulation <- character(0)
plain_case$environment <- as.data.frame(
  .ectophys$microhabitat_environment_cpp(still_case$microclimate, "surface", 0, 0, 0, "polynomials")$columns)
plain_case$microclimate <- NULL
plain <- as.data.frame(run_case(plain_case))
common <- intersect(names(plain), names(still))
if (!all(vapply(common, function(k) identical(plain[[k]], still[[k]]), TRUE))) {
  failures["never_moves"] <- "behaviour that never moves differs from the run without behaviour"
}
# a male from an Add-my-Pet entry with z_m (amp_parameters): {p_Am} = z_m [p_M] / kappa,
# {p_Xm} times z_m / z, the puberty threshold E_Hpm and the buffer released continuously
entry <- list(z = 2, z.m = 1.5, p.M = 20, kap = 0.8, E.Hp = 1000, E.Hpm = 600)
female <- amp_parameters(entry, base = "newt")
male <- amp_parameters(entry, base = "newt", sex = "male")
male_ok <- isTRUE(all.equal(c(female$deb_p_Am, male$deb_p_Am, male$deb_p_Xm / female$deb_p_Xm, male$deb_E_Hp),
                            c(50, 37.5, 0.75, 600))) && male$deb_reproduction == "continuous"
if (!male_ok) failures["male"] <- "amp_parameters(sex = \"male\") does not give the male"
table_ok <- identical(model_values(), readRDS(file.path(test_dir, "reference", "parameter_table.rds")))
if (!table_ok) failures["parameter_table"] <- "parameter table differs"
timing <- sapply(c("frog", "newt", "lizard"), function(preset) {
  case <- cases[[paste0(preset, "_year_open")]]
  min(replicate(3, system.time(run_case(case))[["elapsed"]]))
})
reference_timing <- readRDS(file.path(test_dir, "reference", "timing.rds"))
cat(sprintf("%d cases compared, %d failed\n", length(reference), length(setdiff(names(failures), c("parameter_table", "never_moves", "male")))))
cat("behaviour that never moves:", if (is.na(failures["never_moves"])) "identical to the run without behaviour" else "DIFFERENT", "\n")
cat("parameter table:", if (table_ok) "identical" else "DIFFERENT", "\n")
cat("male from an entry:", if (male_ok) "as expected" else "WRONG", "\n")
cat("year-run times (s), reference -> now:\n")
print(round(rbind(reference = reference_timing, now = timing), 3))
if (length(failures)) {
  cat("FAILURES:\n"); for (n in names(failures)) cat(" ", n, ":", failures[[n]], "\n")
  quit(status = 1)
}
if (any(timing > 1.1 * reference_timing)) cat("WARNING: slower than the reference\n")
cat("all tests passed\n")
