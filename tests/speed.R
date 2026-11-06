# How long year-long runs take, to check the speeds quoted in the documents:
#   Rscript tests/speed.R                the runs with the default solver (automatic)
#   Rscript tests/speed.R solvers        every run with each solver
# (hydration_max, the largest hydration of the year, is at most 1 in a correct run)
#   Rscript tests/speed.R accuracy       also the error of each run against one with
#                                        tolerances a million times tighter (with behaviour,
#                                        the largest is an hour whose choice of place went
#                                        the other way; the mean is the integration error)
# A typical year at Madison, Wisconsin (NicheMapR's micro_global, hourly, the shade run up
# to 90%), every run with on_lethal_dehydration = "rehydrate". Each time is the best of
# three runs. The times depend on the machine; the steps and evaluations do not.
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
test_dir <- normalizePath(dirname(sub("^--file=", "", script)))
source(file.path(test_dir, "..", "r", "R", "ectophys.R"))
suppressPackageStartupMessages(library(NicheMapR))
options(width = 200)
what <- commandArgs(trailingOnly = TRUE)

# the microclimate: that of the guide if it has been made, else made now (a few seconds)
guide_micro <- file.path(test_dir, "..", "..", "paper", "docs", "guide", "cache", "madison.rds")
micro <- if (file.exists(guide_micro)) readRDS(guide_micro) else
  micro_global(loc = c(-89.40, 43.07), timeinterval = 365, nyears = 1, runmoist = 1,
               runshade = 1, minshade = 0, maxshade = 90)
site <- model_environment(micro)
# the pond: a run of aquaclim on the same microclimate (~/Documents/GitHub/aquaclim, or the
# folder in AQUACLIM_DIR), 1 m deep at the rim
source(file.path(Sys.getenv("AQUACLIM_DIR", path.expand("~/Documents/GitHub/aquaclim")), "R", "aquaclim.R"))
pond <- model_environment(micro, run_aqua(aqua_weather(micro), aqua_parameters(depth_max_m = 1, area_m2 = 100,
                                          light_attenuation_per_m = 3), aqua_settings()))

# the runs: an environment, an animal and the settings that differ from rehydrate
rehydrate <- model_settings(on_lethal_dehydration = "rehydrate")
shade <- list(shade_percent = 50)
lizard_20g <- model_parameters("lizard", shade, standard_mass_g = 20)
runs <- list(
  frog_60g = list(site, model_parameters("frog", shade)),
  frog_2g = list(site, model_parameters("frog", shade, standard_mass_g = 2)),
  newt_1g = list(site, model_parameters("newt", shade, standard_mass_g = 1)),
  newt_0.5g = list(site, model_parameters("newt", shade, standard_mass_g = 0.5)),
  lizard_20g = list(site, lizard_20g),
  lizard_20g_shell = list(site, model_parameters(lizard_20g, thermal_layers = "core_shell",
                                                 shell_mass_fraction = 0.2)),
  lizard_20g_limbs = list(site, model_parameters(lizard_20g, appendages = "limbs",
                                                 appendage_area_fraction = 0.35,
                                                 appendage_mass_fraction = 0.25,
                                                 appendage_diameter_m = 0.005,
                                                 appendage_tissue_conductance_W_K = 0.002)),
  iguana_3.2kg_nodes = list(site, model_parameters("lizard", shade, standard_mass_g = 3200,
    thermal_layers = "core_shell", shell_mass_fraction = 0.2, appendages = "limbs",
    appendage_area_fraction = 0.35, appendage_mass_fraction = 0.25,
    appendage_diameter_m = 0.03, appendage_tissue_conductance_W_K = 0.015,
    blood_flow_heating_g_kg_s = 0.44, blood_flow_appendage_heating_g_kg_s = 0.56)),
  crocodile_6kg_in_water = list(pond, model_parameters("lizard", standard_mass_g = 6000,
    shape = "cylinder", shape_ratio_b = 9.4, microhabitat = "water",
    submerged_fraction = 0.4, skin_regions = "by_medium")),
  tadpole_0.5g = list(pond, model_parameters("frog", standard_mass_g = 0.5,
    microhabitat = "water", water_depth_fraction = 0.5, active_places = "water",
    refuges = character(0))),
  lizard_20g_behaviour = list(site, model_parameters("lizard", standard_mass_g = 20),
                              list(regulation = "temperature")),
  frog_20g_behaviour = list(site, model_parameters("frog", standard_mass_g = 20),
                            list(regulation = c("temperature", "water"))),
  newt_1g_behaviour = list(site, model_parameters("newt", standard_mass_g = 1),
                           list(regulation = c("temperature", "water"))),
  lizard_steady_state_behaviour = list(site, model_parameters("lizard"),
                                       list(regulation = "temperature",
                                            mode = "steady_state")))

# one run: the best time of three, what the integrator did, and the run itself
time_run <- function(run, ...) {
  settings <- model_settings(rehydrate, if (length(run) > 2) run[[3]] else list(), ...)
  seconds <- numeric(3)
  for (i in 1:3) seconds[i] <- system.time(out <- run_model(run[[1]], run[[2]], settings))[["elapsed"]]
  info <- attr(out, "info")
  count <- function(name) if (name %in% names(info)) as.numeric(info[[name]]) else NA
  list(out = out, row = data.frame(seconds = min(seconds), hydration_max = round(max(out$hydration), 5),
                                   steps = count("steps_accepted"),
                                   rejected = count("steps_rejected"),
                                   evaluations = count("evaluations"),
                                   rosenbrock_steps = count("steps_rosenbrock"),
                                   predictions = count("predictions")))
}

solvers <- if ("solvers" %in% what) c("automatic", "dormand_prince", "rosenbrock") else "automatic"
rows <- list()
for (name in names(runs)) {
  steady <- length(runs[[name]]) > 2 && identical(runs[[name]][[3]]$mode, "steady_state")
  for (solver in if (steady) "automatic" else solvers) {
    timed <- time_run(runs[[name]], solver = solver)
    row <- cbind(run = name, solver = if (steady) "(steady state)" else solver, timed$row)
    if ("accuracy" %in% what && !steady) {
      # the largest and the mean difference of the core temperature over the year
      tight <- time_run(runs[[name]], solver = "dormand_prince", solver_tolerance = 1e-9,
                        solver_tolerance_C = 1e-9)
      difference <- abs(timed$out$temperature_core_C - tight$out$temperature_core_C)
      row$largest_error_C <- signif(max(difference), 2)
      row$mean_error_C <- signif(mean(difference), 2)
    }
    rows[[length(rows) + 1]] <- row
    message(name, " ", solver, ": ", round(row$seconds, 3), " s")
  }
}
columns <- unique(unlist(lapply(rows, names)))
for (i in seq_along(rows)) rows[[i]][setdiff(columns, names(rows[[i]]))] <- NA
table <- do.call(rbind, rows)
table$seconds <- round(table$seconds, 3)
cat("\nA year at Madison (", R.version$platform, ")\n\n", sep = "")
print(table, row.names = FALSE)
