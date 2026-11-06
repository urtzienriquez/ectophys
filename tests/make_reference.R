# Writes the reference outputs of the regression cases with the current code:
#   Rscript tests/make_reference.R
# Run it only when a change of results is intended, after checking the differences.
# (needs NicheMapR only to create the environments in data/ the first time)
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_dir <- normalizePath(dirname(sub("^--file=", "", script)))
source(file.path(test_dir, "..", "r", "R", "ectophys.R"))
if (!file.exists(file.path(test_dir, "data", "madison_year_open.csv"))) {
  suppressPackageStartupMessages(library(NicheMapR))
  micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, nyears = 1, runmoist = 1,
                        runshade = 1, minshade = 0, maxshade = 90)
  shades <- c(open = 0, shade50 = 50)
  for (name in names(shades)) {
    environment <- environment_at(model_environment(micro), model_parameters(shade_percent = shades[[name]]))
    environment$date <- NULL
    utils::write.csv(environment, file.path(test_dir, "data", sprintf("madison_year_%s.csv", name)),
                     row.names = FALSE)
  }
  soil <- attr(environment_at(model_environment(micro), model_parameters()), "soil_parameters")
  utils::write.csv(data.frame(name = names(soil), value = unlist(lapply(soil, as.character))),
                   file.path(test_dir, "data", "madison_soil_parameters.csv"), row.names = FALSE)
}
if (!file.exists(file.path(test_dir, "data", "madison_year_retreat_shade_10cm.csv"))) {
  suppressPackageStartupMessages(library(NicheMapR))
  micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, nyears = 1, runmoist = 1,
                        runshade = 1, minshade = 0, maxshade = 90)
  retreat <- environment_at(model_environment(micro), model_parameters(microhabitat = "retreat_shade_10cm"))
  retreat$date <- NULL
  utils::write.csv(retreat, file.path(test_dir, "data", "madison_year_retreat_shade_10cm.csv"), row.names = FALSE)
}
if (!file.exists(file.path(test_dir, "data", "madison_microclimate.rds"))) {
  suppressPackageStartupMessages(library(NicheMapR))
  micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, nyears = 1, runmoist = 1,
                        runshade = 1, minshade = 0, maxshade = 90)
  climate <- .microclimate_from_micro(micro)
  saveRDS(climate, file.path(test_dir, "data", "madison_microclimate.rds"), compress = "xz")
}
source(file.path(test_dir, "cases.R"))
cases <- test_cases()
outputs <- lapply(cases, function(case) {
  out <- run_case(case)
  list(output = as.data.frame(out), info = attr(out, "info"))
})
saveRDS(outputs, file.path(test_dir, "reference", "outputs.rds"), compress = "xz")
saveRDS(model_values(), file.path(test_dir, "reference", "parameter_table.rds"))
# timing of year-long runs (best of three)
timing <- sapply(c("frog", "newt", "lizard"), function(preset) {
  case <- cases[[paste0(preset, "_year_open")]]
  min(replicate(3, system.time(run_case(case))[["elapsed"]]))
})
saveRDS(timing, file.path(test_dir, "reference", "timing.rds"))
cat(length(outputs), "reference cases written; year-run times (s):\n")
print(round(timing, 3))
