# Regression tests: reruns every case of cases.R and compares with reference/.
#   Rscript tests/run_tests.R
# Outputs must agree to a relative tolerance of 1e-12 (a change of the code must not change
# any result unless intended); the parameter table must be identical; behaviour that never
# moves must give exactly the run without behaviour; food given hourly must follow its rule; a
# missing value in a microclimate must be refused; the times of year-long runs are reported
# against the reference.
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_dir <- normalizePath(dirname(sub("^--file=", "", script)))
source(file.path(test_dir, "..", "r", "R", "ectophys.R"))
source(file.path(test_dir, "cases.R"))
reference <- readRDS(file.path(test_dir, "reference", "outputs.rds"))
cases <- test_cases()
tolerance <- 1e-12
# The references hold only with the compiler they were made with: another rounds a last digit
# differently, which the integrator's step control carries up to its own tolerance, a choice of
# place can then flip, and the solver's counts in the run information change. The continuous
# integration (several compilers) skips them: ECTOPHYS_REFERENCES = skip. The checks below them
# need no reference.
compare_references <- Sys.getenv("ECTOPHYS_REFERENCES", "compare") != "skip"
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
for (name in if (compare_references) names(reference)) {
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
  .ectophys$place_environment_cpp(.parameter_text(.given_values(model_parameters(microhabitat = "surface", shade_percent = 0),
                                                                 model_settings())), still_case$microclimate))
plain_case$microclimate <- NULL
plain <- as.data.frame(run_case(plain_case))
common <- intersect(names(plain), names(still))
if (!all(vapply(common, function(k) identical(plain[[k]], still[[k]]), TRUE))) {
  failures["never_moves"] <- "behaviour that never moves differs from the run without behaviour"
}
# a male from an Add-my-Pet entry with z_m (amp_parameters): {p_Am} = z_m [p_M] / kappa,
# the puberty threshold E_Hpm and the buffer released continuously
entry <- list(z = 2, z.m = 1.5, p.M = 20, kap = 0.8, E.Hp = 1000, E.Hpm = 600)
female <- amp_parameters(entry, base = "newt")
male <- amp_parameters(entry, base = "newt", sex = "male")
male_ok <- isTRUE(all.equal(c(female$deb_p_Am, male$deb_p_Am, male$deb_E_Hp), c(50, 37.5, 600))) &&
  male$deb_reproduction == "continuous"
if (!male_ok) failures["male"] <- "amp_parameters(sex = \"male\") does not give the male"
# food given hourly goes, under its name, to the model, which takes that of the kind of place
# before deb_X (food_density): an hourly deb_X_surface equal to the constant deb_X gives the
# run with deb_X alone, and a constant deb_X_surface comes before an hourly deb_X
fed_hours <- 24 * 60
fed <- data.frame(time_s = 3600 * (seq_len(fed_hours) - 1), temperature_core_C = 25, foraging = 1)
fed_reserve <- function(...) {
  run_model(model_environment(fed, ...), model_parameters("lizard", deb_K = 1),
            model_settings(mode = "given", deb = "std", metabolism = "deb", deb_start = "egg"))$reserve_J
}
food_ok <- identical(fed_reserve(deb_X = 2, deb_X_surface = rep(2, fed_hours)), fed_reserve(deb_X = 2)) &&
  identical(fed_reserve(deb_X = rep(2, fed_hours), deb_X_surface = 3), fed_reserve(deb_X_surface = 3))
if (!food_ok) failures["hourly_food"] <- "food given hourly is not that of the kind of place before deb_X"
# a missing value in a microclimate is refused at the start, not a NaN deep in the run
holed_case <- still_case
holed_case$microclimate$open_temperature_air_C[10] <- NA
holed_ok <- grepl("must be a finite number", tryCatch({run_case(holed_case); ""}, error = conditionMessage))
if (!holed_ok) failures["missing_value"] <- "a missing value in a microclimate is not refused"
# values the model refuses rather than run with: a fraction above 1, a key repeated in a file, a
# value of a microclimate given with a table, an impossible food density of a place, a shade
# limit out of order in an hour, a Campbell soil without pores or with b = 0, days without end,
# a period given twice in a life cycle file, a period's hours other than 0 or 1, a continuous
# release with a batch buffer, a negative skin resistance, oxygen extraction above 100%, a
# table's cover transmissivity below 0, a table's soil without pores, a day of the year or an
# hour out of range, a negative dew drinking time, text in a column of numbers, a missing body
# mass, a decision to explain with an impossible hydration, an unknown value of the moment or an
# energy budget, and the core from the skin of an animal with limbs
refused <- function(expr) inherits(tryCatch({ force(expr); NULL }, error = function(e) e), "error")
week <- read_environment("madison_year_open.csv")[1:48, ]
checks_ok <- refused(run_model(model_environment(week), model_parameters(skin_wet_fraction = 3), model_settings())) &&
  refused(model_parameters({ file <- tempfile(); writeLines(c("standard_mass_g = 5", "standard_mass_g = 6"), file); file })) &&
  refused(run_model(model_environment(week, solar_diffuse_fraction = 0.3), model_parameters(), model_settings())) &&
  refused(run_model(model_environment(week, deb_X_surface = -5), model_parameters(), model_settings())) &&
  refused({ bad <- still_case; bad$microclimate$shade_max_percent[5] <- -5; run_case(bad) }) &&
  refused(run_model(model_environment(week), model_parameters(soil_campbell_b = 0), model_settings())) &&
  refused(run_model(model_environment(week), model_parameters(soil_bulk_density_Mg_m3 = 3), model_settings())) &&
  refused(run_model(model_environment(week), model_life_cycle(model_parameters(),
                                                periods = list(a = model_period(list(shade_percent = 10), days = "1-inf"))),
                    model_settings())) &&
  refused(model_life_cycle({ file <- tempfile(); writeLines(c("[period a]", "days = 1-10", "[period a]", "days = 20"), file); file })) &&
  refused(run_model(model_environment(week), model_life_cycle(model_parameters(),
                                                periods = list(a = model_period(list(shade_percent = 10), hours = c(TRUE, NA, rep(FALSE, 46))))),
                    model_settings())) &&
  refused(run_model(model_environment(week), model_parameters("newt"),
                    model_settings(deb = "std", deb_batch = "pecquerie", deb_lambda = 0.5, deb_reproduction = "continuous"))) &&
  refused(run_model(model_environment(week), model_parameters(skin_resistance_s_m = -40), model_settings())) &&
  refused(run_model(model_environment(week), model_parameters(oxygen_extraction_percent = 400), model_settings())) &&
  refused(run_model(model_environment(transform(week, cover_fraction = 1, cover_transmissivity = -0.5)),
                    model_parameters(), model_settings())) &&
  refused(run_model(model_environment(transform(week, soil_bulk_density_Mg_m3 = 3)), model_parameters(), model_settings())) &&
  refused(run_model(model_environment(transform(week, day_of_year = 400)), model_parameters(), model_settings())) &&
  refused(run_model(model_environment(transform(week, hour = 24)), model_parameters(), model_settings())) &&
  refused(run_model(model_environment(week, drinking_dew_h = -5), model_parameters(), model_settings())) &&
  refused(run_model(model_environment(transform(week, wind_speed_m_s = "calm")), model_parameters(), model_settings())) &&
  refused(body_geometry(model_parameters(), c(5, NA))) &&
  refused(.ectophys$explain_behaviour_cpp(.parameter_text(.given_values(model_parameters("lizard"), model_settings(regulation = "temperature"), list())),
                                         still_case$microclimate, c(day_of_year = "180", hour = "12", temperature_core_C = "30", hydration = "-1"))) &&
  refused(.ectophys$explain_behaviour_cpp(.parameter_text(.given_values(model_parameters("lizard"), model_settings(regulation = "temperature"), list())),
                                         still_case$microclimate, c(day_of_year = "180", hour = "12", temperature_core_C = "30", hydratoin = "0.7"))) &&
  refused(.ectophys$explain_behaviour_cpp(.parameter_text(.given_values(model_parameters("lizard"), model_settings(regulation = "temperature", deb = "std"), list())),
                                         still_case$microclimate, c(day_of_year = "180", hour = "12", temperature_core_C = "30"))) &&
  refused(core_from_skin(model_environment(transform(week, temperature_skin_C = temperature_air_C + 2)),
                         model_parameters(appendages = "limbs", appendage_area_fraction = 0.3, appendage_mass_fraction = 0.2,
                                          appendage_diameter_m = 0.01), model_settings()))
if (!checks_ok) failures["checks"] <- "an impossible value was not refused"
table_ok <- identical(model_values(), readRDS(file.path(test_dir, "reference", "parameter_table.rds")))
if (!table_ok) failures["parameter_table"] <- "parameter table differs"
if (compare_references) {
  timing <- sapply(c("frog", "newt", "lizard"), function(preset) {
    case <- cases[[paste0(preset, "_year_open")]]
    min(replicate(3, system.time(run_case(case))[["elapsed"]]))
  })
  reference_timing <- readRDS(file.path(test_dir, "reference", "timing.rds"))
  cat(sprintf("%d cases compared, %d failed\n", length(reference), length(setdiff(names(failures), c("parameter_table", "never_moves", "male", "hourly_food", "missing_value", "checks")))))
} else {
  cat("regression references: not compared (ECTOPHYS_REFERENCES = skip)\n")
}
cat("behaviour that never moves:", if (is.na(failures["never_moves"])) "identical to the run without behaviour" else "DIFFERENT", "\n")
cat("parameter table:", if (table_ok) "identical" else "DIFFERENT", "\n")
cat("male from an entry:", if (male_ok) "as expected" else "WRONG", "\n")
cat("food given hourly:", if (food_ok) "that of the kind of place, before deb_X" else "WRONG", "\n")
cat("missing value in a microclimate:", if (holed_ok) "refused" else "NOT REFUSED", "\n")
cat("impossible values:", if (checks_ok) "refused" else "NOT REFUSED", "\n")
if (compare_references) {
  cat("year-run times (s), reference -> now:\n")
  print(round(rbind(reference = reference_timing, now = timing), 3))
}
if (length(failures)) {
  cat("FAILURES:\n"); for (n in names(failures)) cat(" ", n, ":", failures[[n]], "\n")
  quit(status = 1)
}
if (compare_references && any(timing > 1.1 * reference_timing)) cat("WARNING: slower than the reference\n")
cat("all tests passed\n")
