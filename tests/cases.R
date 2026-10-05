# Regression cases: runs whose outputs must not change when the code is reorganised.
# Used by make_reference.R (writes reference/) and run_tests.R (compares with it).
# The environments are CSV files in data/ (made once by make_reference.R from NicheMapR),
# so the tests themselves need only this repository.

read_environment <- function(name) utils::read.csv(file.path(test_dir, "data", name))

# the hours `rows` of a microclimate (as R/tracy_model.R prepares it for the model)
slice_microclimate <- function(climate, rows) {
  lapply(climate, function(x) {
    if (is.matrix(x)) x[rows, , drop = FALSE] else if (length(x) == length(climate$global_solar_W_m2)) x[rows] else x
  })
}

test_cases <- function() {
  year_open <- read_environment("madison_year_open.csv")
  year_shade <- read_environment("madison_year_shade50.csv")
  year_retreat <- read_environment("madison_year_retreat_shade_10cm.csv")
  soil <- utils::read.csv(file.path(test_dir, "data", "madison_soil_parameters.csv"))
  soil <- stats::setNames(as.list(soil$value), soil$name)
  soil$soil_hydraulics <- as.character(soil$soil_hydraulics)
  for (n in setdiff(names(soil), "soil_hydraulics")) soil[[n]] <- as.numeric(soil[[n]])
  week <- year_open[year_open$time_s < 7 * 86400 + 1 & year_open$time_s >= 0, ]
  summer_week <- year_open[year_open$time_s >= 180 * 86400 & year_open$time_s <= 187 * 86400, ]
  summer_week$time_s <- summer_week$time_s - summer_week$time_s[1]
  winter_week <- year_open[year_open$time_s >= 10 * 86400 & year_open$time_s <= 17 * 86400, ]
  winter_week$time_s <- winter_week$time_s - winter_week$time_s[1]
  # steady-state rows: every 7th hour of the year (covers sun, night, frost, heat)
  sample_rows <- year_open[seq(1, nrow(year_open), by = 7), ]
  absorbed <- sample_rows[seq(1, nrow(sample_rows), by = 10), c("air_temperature_C", "relative_humidity_percent",
                                                                "wind_speed_m_s", "substrate_temperature_C")]
  absorbed$absorbed_radiation_W_m2 <- 0.97 * 5.670367e-8 * (absorbed$air_temperature_C + 273.15)^4 + 200
  surface <- sample_rows[seq(1, nrow(sample_rows), by = 10), ]
  surface$surface_temperature_C <- surface$air_temperature_C + 2

  climate <- readRDS(file.path(test_dir, "data", "madison_microclimate.rds"))
  summer_week_climate <- slice_microclimate(climate, 180 * 24 + seq_len(7 * 24 + 1))

  cases <- list()
  add <- function(name, environment, mode, preset = "frog", ..., microclimate = NULL) {
    cases[[name]] <<- list(environment = environment, mode = mode, preset = preset,
                           values = c(soil, list(...)), microclimate = microclimate)
  }
  for (preset in c("frog", "newt", "lizard")) {
    add(paste0(preset, "_year_open"), year_open, "transient", preset, on_lethal_dehydration = "rehydrate",
        output_interval_s = 21600)
    add(paste0(preset, "_year_shade50"), year_shade, "transient", preset, on_lethal_dehydration = "rehydrate",
        output_interval_s = 21600)
    add(paste0(preset, "_steady"), sample_rows, "steady_state", preset)
    add(paste0(preset, "_core_from_surface"), surface, "core_from_surface", preset)
    add(paste0(preset, "_geometry"), NULL, "geometry", preset)
    add(paste0(preset, "_absorbed"), absorbed, "steady_state", preset)
    add(paste0(preset, "_stop"), summer_week, "transient", preset, on_lethal_dehydration = "stop")
  }
  # every value of every option (frog preset unless the option needs another body)
  non_frog <- list(internal_conduction = "uniform_heat_generation")
  for (shape in c("tracy_frog", "lizard", "cylinder", "ellipsoid", "custom_allometry")) {
    for (convection in c("tracy_frog", "nichemapr")) {
      extra <- if (shape == "tracy_frog") list() else non_frog
      do.call(add, c(list(paste("shape", shape, convection, sep = "_"), sample_rows, "steady_state", "frog",
                          shape = shape, convection = convection), extra))
      do.call(add, c(list(paste("week", shape, convection, sep = "_"), week, "transient", "frog",
                          shape = shape, convection = convection, on_lethal_dehydration = "rehydrate"), extra))
    }
  }
  for (posture in c("normal_to_sun", "parallel_to_sun", "average")) {
    add(paste0("posture_", posture), sample_rows, "steady_state", "newt", sun_posture = posture)
  }
  add("conduction_uniform_frog", sample_rows, "steady_state", "frog", internal_conduction = "uniform_heat_generation")
  for (value in c("saturated", "water_potential")) add(paste0("skin_", value), week, "transient", "frog", skin_humidity = value)
  for (value in c("skin_temperature", "at_zero_C")) add(paste0("below_zero_", value), winter_week, "transient", "newt",
                                                         skin_vapour_below_zero = value)
  for (value in c("polynomial", "specific_hydration")) add(paste0("potential_", value), summer_week, "transient", "frog",
                                                           water_potential_model = value, on_lethal_dehydration = "rehydrate")
  for (value in c("campbell", "skin_limited")) add(paste0("soil_", value), week, "transient", "frog", soil_hydraulics = value)
  for (value in c("disk", "printed")) add(paste0("contact_", value), week, "transient", "frog", soil_contact_radius = value)
  add("no_floor", sample_rows, "steady_state", "frog", free_convection_floor = FALSE)
  add("no_metabolism_respiration", sample_rows, "steady_state", "frog", include_metabolism = FALSE,
      include_respiration = FALSE)
  add("eyes_lizard_week", summer_week, "transient", "lizard")
  add("skin_resistance", week, "transient", "frog", skin_vapour_resistance_s_m = 300)
  add("no_urination", week, "transient", "frog", allow_urination = FALSE)
  add("enhancement", sample_rows, "steady_state", "frog", convection_enhancement = 1.5)
  # microhabitats and postures
  add("newt_year_retreat_shade_10cm", year_retreat, "transient", "newt", on_lethal_dehydration = "rehydrate",
      output_interval_s = 21600)
  add("frog_retreat_steady", year_retreat[seq(1, nrow(year_retreat), by = 7), ], "steady_state", "frog")
  add("water_conserving_frog", summer_week, "transient", "frog", water_conserving_posture = TRUE,
      water_conserving_exposed_fraction = 0.7, water_conserving_contact_fraction = 1.2,
      on_lethal_dehydration = "rehydrate")
  add("water_conserving_newt", sample_rows, "steady_state", "newt", water_conserving_posture = TRUE,
      water_conserving_exposed_fraction = 0.6, water_conserving_contact_fraction = 1.5)
  # behaviour (from the microclimate)
  add("lizard_year_behaviour_precise", NULL, "transient", "lizard", thermoregulation = TRUE,
      thermoregulation_precision = 1, on_lethal_dehydration = "rehydrate", output_interval_s = 21600,
      microclimate = climate)
  add("frog_year_behaviour", NULL, "transient", "frog", thermoregulation = TRUE, hydroregulation = TRUE,
      voluntary_minimum_temperature_C = 10, voluntary_maximum_temperature_C = 30, preferred_temperature_C = 22,
      water_conserving_exposed_fraction = 0.7, on_lethal_dehydration = "rehydrate", output_interval_s = 21600,
      microclimate = climate)
  add("newt_week_behaviour", NULL, "transient", "newt", thermoregulation = TRUE, hydroregulation = TRUE,
      thermoregulation_precision = 0.5, regulation_priority = "temperature", retreat_ground = "both",
      retreat_depths_cm = c(5, 20, 50), shade_percent = 30, on_lethal_dehydration = "rehydrate",
      microclimate = summer_week_climate)
  add("lizard_year_nichemapr_rules", NULL, "transient", "lizard", thermoregulation = TRUE,
      behaviour_rules = "nichemapr", active_by_day = TRUE, active_at_twilight = FALSE, active_at_night = FALSE,
      on_lethal_dehydration = "rehydrate", output_interval_s = 21600, microclimate = climate)
  # steady state every hour with behaviour (as NicheMapR's transient = 0)
  add("lizard_year_nichemapr_rules_steady_state", NULL, "steady_state", "lizard", thermoregulation = TRUE,
      behaviour_rules = "nichemapr", active_by_day = TRUE, active_at_twilight = FALSE, active_at_night = FALSE,
      microclimate = climate)
  add("frog_year_nichemapr_rules_steady_state", NULL, "steady_state", "frog", thermoregulation = TRUE,
      behaviour_rules = "nichemapr", frog_silhouette = "nichemapr", microclimate = climate)
  # NicheMapR activity: only crepuscular (active at every hour, as ECTOTHERM.f), nocturnal
  # and crepuscular, and no burrows (burrow = 0)
  add("lizard_year_nichemapr_crepuscular_only", NULL, "steady_state", "lizard", thermoregulation = TRUE,
      behaviour_rules = "nichemapr", active_by_day = FALSE, active_at_twilight = TRUE, active_at_night = FALSE,
      microclimate = climate)
  add("frog_year_nichemapr_nocturnal", NULL, "steady_state", "frog", thermoregulation = TRUE,
      behaviour_rules = "nichemapr", frog_silhouette = "nichemapr", active_by_day = FALSE, active_at_twilight = TRUE,
      active_at_night = TRUE, voluntary_minimum_temperature_C = 10, voluntary_maximum_temperature_C = 30,
      preferred_temperature_C = 22, basking_minimum_temperature_C = 10, emergence_minimum_temperature_C = 10,
      microclimate = climate)
  add("lizard_year_nichemapr_no_burrow", NULL, "steady_state", "lizard", thermoregulation = TRUE,
      behaviour_rules = "nichemapr", retreat_depths_cm = numeric(0), microclimate = climate)
  # behaviour that never needs to move: must equal lizard_year_open (checked by run_tests.R)
  add("lizard_year_never_moves", NULL, "transient", "lizard", thermoregulation = TRUE,
      voluntary_minimum_temperature_C = -100, voluntary_maximum_temperature_C = 100,
      on_lethal_dehydration = "rehydrate", output_interval_s = 21600, microclimate = climate)
  cases
}

run_case <- function(case) {
  parameters <- set_parameters(model_parameters(case$preset), case$values)
  run_tracy_model(case$environment, mode = case$mode, parameters = parameters,
                  microclimate = case$microclimate)
}
