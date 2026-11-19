# Regression cases: runs whose outputs must not change when the code is reorganised.
# Used by make_reference.R (writes reference/) and run_tests.R (compares with it).
# The environments are CSV files in data/ (made once by make_reference.R from NicheMapR),
# so the tests themselves need only this repository.

# values of any group split by group: list(parameters, settings, environment), each a named list
values_by_group <- function(values) {
  table <- model_values()
  group <- stats::setNames(table$group, table$name)[names(values)]
  unknown <- names(values)[is.na(group)]
  if (length(unknown) > 0) stop("unknown name(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  lapply(c(parameters = "animal_parameters", settings = "run_settings", environment = "environment_conditions"),
         function(g) values[group == g])
}

read_environment <- function(name) utils::read.csv(file.path(test_dir, "data", name))

# the hours `rows` of a microclimate (as r/R/ectophys.R prepares it for the model)
slice_microclimate <- function(climate, rows) {
  lapply(climate, function(x) {
    if (is.matrix(x)) x[rows, , drop = FALSE] else if (length(x) == length(climate$solar_global_W_m2)) x[rows] else x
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
  absorbed <- sample_rows[seq(1, nrow(sample_rows), by = 10), c("temperature_air_C", "humidity_air_percent",
                                                                "wind_speed_m_s", "temperature_substrate_C")]
  absorbed$radiation_absorbed_W_m2 <- 0.97 * 5.670367e-8 * (absorbed$temperature_air_C + 273.15)^4 + 200
  skin <- sample_rows[seq(1, nrow(sample_rows), by = 10), ]
  skin$temperature_skin_C <- skin$temperature_air_C + 2

  climate <- readRDS(file.path(test_dir, "data", "madison_microclimate.rds"))
  summer_week_climate <- slice_microclimate(climate, 180 * 24 + seq_len(7 * 24 + 1))

  cases <- list()
  add <- function(name, environment, mode, preset = "frog", ..., microclimate = NULL, life = NULL) {
    cases[[name]] <<- list(environment = environment, mode = mode, preset = preset,
                           values = utils::modifyList(soil, list(...)), microclimate = microclimate, life = life)
  }
  for (preset in c("frog", "newt", "lizard")) {
    add(paste0(preset, "_year_open"), year_open, "transient", preset, on_lethal_dehydration = "rehydrate",
        output_interval_s = 21600)
    add(paste0(preset, "_year_shade50"), year_shade, "transient", preset, on_lethal_dehydration = "rehydrate",
        output_interval_s = 21600)
    add(paste0(preset, "_steady"), sample_rows, "steady_state", preset)
    add(paste0(preset, "_core_from_skin"), skin, "core_from_skin", preset)
    add(paste0(preset, "_geometry"), NULL, "geometry", preset)
    add(paste0(preset, "_absorbed"), absorbed, "steady_state", preset)
    add(paste0(preset, "_stop"), summer_week, "transient", preset, on_lethal_dehydration = "stop")
  }
  # every value of every option (frog preset unless the option needs another body): the
  # bodies, the allometric frog (Tracy's, the default), the allometric lizard (NicheMapR's)
  # and the solids
  lizard_body <- list(shape = "allometric", area_total_coefficient_cm2 = 10.4713, area_total_exponent = 0.688,
                      area_contact_coefficient_cm2 = 1.04713, area_contact_exponent = 0.688,
                      silhouette = "allometric", silhouette_normal_coefficient_cm2 = 3.798,
                      silhouette_normal_exponent = 0.683, silhouette_parallel_coefficient_cm2 = 0.694,
                      silhouette_parallel_exponent = 0.743, shape_solid = "cylinder")
  bodies <- list(allometric_frog = list(shape = "allometric"), allometric_lizard = lizard_body,
                 cylinder = list(shape = "cylinder"), ellipsoid = list(shape = "ellipsoid"))
  non_frog <- list(conduction = "uniform_heat_generation")
  for (body in names(bodies)) {
    for (convection in c("tracy_frog", "mixed")) {
      extra <- c(bodies[[body]], if (body == "allometric_frog") list() else non_frog)
      do.call(add, c(list(paste("shape", body, convection, sep = "_"), sample_rows, "steady_state", "frog",
                          convection = convection), extra))
      do.call(add, c(list(paste("week", body, convection, sep = "_"), week, "transient", "frog",
                          convection = convection, on_lethal_dehydration = "rehydrate"), extra))
    }
  }
  for (posture in c("normal_to_sun", "parallel_to_sun", "average")) {
    add(paste0("posture_", posture), sample_rows, "steady_state", "newt", orientation = posture)
  }
  add("conduction_uniform_frog", sample_rows, "steady_state", "frog", conduction = "uniform_heat_generation")
  for (value in c("saturated", "water_potential")) add(paste0("skin_", value), week, "transient", "frog", skin_humidity = value)
  add("below_zero", winter_week, "transient", "newt")
  for (value in c("polynomial", "specific_hydration")) add(paste0("potential_", value), summer_week, "transient", "frog",
                                                           water_potential = value, on_lethal_dehydration = "rehydrate")
  for (value in c("campbell", "skin_limited")) add(paste0("soil_", value), week, "transient", "frog", soil_hydraulics = value)
  for (value in c("disk", "printed")) add(paste0("contact_", value), week, "transient", "frog", uptake_radius = value)
  add("no_floor", sample_rows, "steady_state", "frog", convection_floor = FALSE)
  add("no_metabolism_respiration", sample_rows, "steady_state", "frog", metabolism = "none",
      respiration = FALSE)
  add("eyes_lizard_week", summer_week, "transient", "lizard")
  add("skin_resistance", week, "transient", "frog", skin_resistance_s_m = 300)
  add("no_urination", week, "transient", "frog", urination = FALSE)
  add("enhancement", sample_rows, "steady_state", "frog", convection_enhancement = 1.5)
  # microhabitats and postures
  add("newt_year_retreat_shade_10cm", year_retreat, "transient", "newt", on_lethal_dehydration = "rehydrate",
      output_interval_s = 21600)
  add("frog_retreat_steady", year_retreat[seq(1, nrow(year_retreat), by = 7), ], "steady_state", "frog")
  add("water_conserving_frog", summer_week, "transient", "frog",
      body_states = "water_conserving exposed=0.7 contact=1.2", body_state = "water_conserving",
      on_lethal_dehydration = "rehydrate")
  add("water_conserving_newt", sample_rows, "steady_state", "newt",
      body_states = "water_conserving exposed=0.6 contact=1.2", body_state = "water_conserving")  # contact below A_c (Tracy's hemispheres)
  # behaviour (from the microclimate)
  add("lizard_year_behaviour_precise", NULL, "transient", "lizard", regulation = "temperature",
      temperature_precision = 1, on_lethal_dehydration = "rehydrate", output_interval_s = 21600,
      microclimate = climate)
  add("frog_year_behaviour", NULL, "transient", "frog", regulation = c("temperature", "water"),
      temperature_voluntary_min_C = 10, temperature_voluntary_max_C = 30, temperature_preferred_C = 22,
      body_states = "water_conserving exposed=0.7 when=dry", on_lethal_dehydration = "rehydrate", output_interval_s = 21600,
      microclimate = climate)
  # body states: postures for heat and cold (factors on the areas and silhouettes), a
  # colour change (absorptivity) and a cocoon (skin resistance)
  add("lizard_week_body_states", NULL, "transient", "lizard", regulation = "temperature",
      body_states = c("flattened silhouette=1.3 contact=1.5 when=cold", "stilting contact=0.2 when=hot",
                      "dark solar_absorptivity=0.95 when=cold"),
      on_lethal_dehydration = "rehydrate", microclimate = summer_week_climate)
  add("frog_week_cocoon", NULL, "transient", "frog", regulation = c("temperature", "water"),
      temperature_voluntary_min_C = 10, temperature_voluntary_max_C = 30, temperature_preferred_C = 22,
      body_states = "cocoon exposed=0.5 skin_resistance_s_m=2000 when=dry", on_lethal_dehydration = "rehydrate",
      microclimate = summer_week_climate)
  add("newt_week_behaviour", NULL, "transient", "newt", regulation = c("temperature", "water"),
      temperature_precision = 0.5, regulation_priority = "temperature", retreat_ground = c("open", "shaded"),
      retreat_depths_cm = c(5, 20, 50), shade_percent = 30, on_lethal_dehydration = "rehydrate",
      microclimate = summer_week_climate)
  add("lizard_year_threshold_rules", NULL, "transient", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", active_periods = "day",
      on_lethal_dehydration = "rehydrate", output_interval_s = 21600, microclimate = climate)
  # steady state every hour with behaviour
  add("lizard_year_threshold_rules_steady_state", NULL, "steady_state", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", active_periods = "day",
      microclimate = climate)
  add("frog_year_threshold_rules_steady_state", NULL, "steady_state", "frog", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", silhouette = "normal_parallel", microclimate = climate)
  # threshold rules and activity periods: only crepuscular (active at every hour), nocturnal
  # and crepuscular, and no burrows (burrow = 0)
  add("lizard_year_threshold_crepuscular_only", NULL, "steady_state", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", active_periods = "twilight",
      microclimate = climate)
  add("frog_year_threshold_nocturnal", NULL, "steady_state", "frog", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", silhouette = "normal_parallel", active_periods = c("twilight", "night"), temperature_voluntary_min_C = 10, temperature_voluntary_max_C = 30,
      temperature_preferred_C = 22, temperature_basking_min_C = 10, temperature_emergence_min_C = 10,
      microclimate = climate)
  add("lizard_year_threshold_no_burrow", NULL, "steady_state", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", refuges = character(0), microclimate = climate)
  # water: a frog fixed in water (half a week of the year table, water at a daily cycle
  # between 18 and 24 C, 80% submerged), and a bullfrog with the water as a refuge in a
  # summer week of the microclimate
  water_week <- summer_week
  water_week$temperature_water_C <- 21 + 3 * sin(2 * pi * (water_week$time_s / 86400 - 0.375))
  add("frog_week_in_water", water_week, "transient", "frog", submerged_fraction = 0.8,
      hydration_initial = 0.9)
  water_climate <- summer_week_climate
  water_climate$temperature_water_profile_C <- matrix(21 + 3 * sin(2 * pi * (seq_along(water_climate$solar_global_W_m2) - 1) / 24 - 2.36))
  add("bullfrog_week_water_refuge", NULL, "transient", "frog", standard_mass_g = 300, regulation = c("temperature", "water"), refuges = c("water", "soil"), submerged_fraction = 0.9, temperature_preferred_C = 30,
      temperature_voluntary_min_C = 26, temperature_voluntary_max_C = 33, temperature_precision = 0.5,
      on_lethal_dehydration = "rehydrate", microclimate = water_climate)
  # ponds: the pond of a run of aquaclim on the weather of the microclimate (data/madison_pond.csv,
  # made by make_pond.R: the depth, the ice and the water at every tenth of the depth); a tadpole that moves
  # through the water column (steady state, a year), and in a summer week (transient); and a
  # pond that is dry from day 200 to day 260, where the tadpole waits on the dry bed
  pond <- utils::read.csv(file.path(test_dir, "data", "madison_pond.csv"))
  pond_climate <- climate
  pond_climate$water_depth_cm <- pond$depth_m * 100
  pond_climate$water_ice_m <- pond$ice_m
  pond_climate$temperature_water_profile_C <- unname(as.matrix(pond[grep("^temperature_", names(pond))]))
  tadpole <- list(standard_mass_g = 0.5, microhabitat = "water", active_places = "water", refuges = character(0),
                  water_depth_fraction = 0.5, temperature_preferred_C = 24, temperature_voluntary_min_C = 15,
                  temperature_voluntary_max_C = 30, temperature_precision = 1, regulation = "temperature")
  do.call(add, c(list("tadpole_year_pond_steady", NULL, "steady_state", "newt", microclimate = pond_climate), tadpole))
  do.call(add, c(list("tadpole_week_pond", NULL, "transient", "newt",
                      microclimate = slice_microclimate(pond_climate, 180 * 24 + seq_len(7 * 24 + 1))), tadpole))
  drying_climate <- pond_climate
  drying_climate$water_depth_cm <- ifelse(seq_len(8760) > 200 * 24 & seq_len(8760) <= 260 * 24, 0, pond_climate$water_depth_cm)
  do.call(add, c(list("tadpole_year_pond_drying", NULL, "steady_state", "newt", on_dry_pond = "surface",
                      microclimate = drying_climate), tadpole))
  # sunlight that reaches the submerged tadpole at its depth (attenuated), and the reference
  # properties of liquid water
  deep_week <- slice_microclimate(pond_climate, 180 * 24 + seq_len(7 * 24 + 1))
  do.call(add, c(list("tadpole_week_pond_light", NULL, "transient", "newt", water_light = "attenuated",
                      water_light_attenuation_per_m = 3, microclimate = deep_week), tadpole))
  do.call(add, c(list("tadpole_week_pond_reference_water", NULL, "transient", "newt",
                      water_properties = "reference", microclimate = deep_week), tadpole))
  # measured water: two points, at the surface and at the bottom (as two loggers give it)
  two_points_week <- deep_week
  two_points_week$temperature_water_profile_C <- deep_week$temperature_water_profile_C[, c(1, 11)]
  do.call(add, c(list("tadpole_week_pond_two_points", NULL, "transient", "newt", microclimate = two_points_week),
                 tadpole))
  # life cycles (the energy budget sets the stage): from an egg on the pond bottom, a larva
  # that moves through the water column (metamorphosis at E_Hj), then a juvenile on land;
  # and an adult from puberty that is in the pond from day 80 to day 150 (a breeding
  # period) and lays its clutches only there
  in_pond <- list(microhabitat = "water", active_places = "water", refuges = character(0), water_depth_fraction = 1,
                  foraging_places = "water", spawning_places = "water")
  day_of_year <- rep(1:365, each = 24)
  add("life_cycle_egg_to_juvenile", NULL, "steady_state", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "egg", deb_E_Hj = 1000, temperature_voluntary_min_C = 10,
      temperature_voluntary_max_C = 30, temperature_preferred_C = 22, on_lethal_dehydration = "rehydrate",
      microclimate = pond_climate,
      life = list(stages = list(embryo = c(in_pond, list(water_depth_range = c(1, 1))),
                                larva = c(in_pond, list(water_depth_range = c(0, 1))), juvenile = list()),
                  day_of_year = day_of_year))
  # the same integrated in time, with a period every day (10-14 h) in which the larva and
  # the juvenile keep to another temperature, exactly (the juvenile active then): the animal changes
  # twice a day, and each new one predicts its options with the metabolism of the run's
  # energy budget
  midday <- rep(0:23, 365) %in% 10:14
  add("life_cycle_daily_period_transient", NULL, "transient", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "egg", deb_E_Hj = 1000, temperature_voluntary_min_C = 10,
      temperature_voluntary_max_C = 30, temperature_preferred_C = 22, on_lethal_dehydration = "rehydrate",
      output_interval_s = 21600, microclimate = pond_climate,
      life = list(stages = list(embryo = c(in_pond, list(water_depth_range = c(1, 1))),
                                larva = c(in_pond, list(water_depth_range = c(0, 1))), juvenile = list()),
                  periods = list(larva_midday = list(values = c(in_pond, list(water_depth_range = c(0, 1),
                                                                         temperature_preferred_C = 18,
                                                                         temperature_precision = 1)),
                                                     stages = "larva", hours = midday),
                                 juvenile_midday = list(values = list(temperature_preferred_C = 18, temperature_precision = 1,
                                                                      active_periods = c("day", "twilight", "night")),
                                                        stages = "juvenile", hours = midday)),
                  day_of_year = day_of_year))
  add("life_cycle_romoli", NULL, "steady_state", "newt", regulation = c("temperature", "water"),
      deb = "romoli", metabolism = "deb", deb_start = "egg", deb_E_Hc = 920, deb_E_Hj = 1000,
      deb_b_N = 20, temperature_voluntary_min_C = 10, temperature_voluntary_max_C = 30, temperature_preferred_C = 22,
      on_lethal_dehydration = "rehydrate", microclimate = pond_climate,
      life = list(stages = list(embryo = c(in_pond, list(water_depth_range = c(1, 1))),
                                larva = c(in_pond, list(water_depth_range = c(0, 1))), juvenile = list()),
                  day_of_year = day_of_year))
  # an egg on land with behaviour stays at its usual place until it hatches; an egg of a
  # viviparous species is carried by its mother (the body of the run is hers, 2 g, with her
  # behaviour) until birth
  add("egg_on_land_stays_put", NULL, "transient", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "egg", shade_percent = 50,
      on_lethal_dehydration = "rehydrate", output_interval_s = 21600, microclimate = climate)
  add("egg_carried_by_mother", NULL, "transient", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "egg", deb_reproduction_mode = "viviparous",
      standard_mass_g = 2, on_lethal_dehydration = "rehydrate", output_interval_s = 21600,
      microclimate = climate)
  # wet ground: in the hours with water at the surface (5-8 h) the frog takes up free water
  add("frog_week_wet_ground", NULL, "transient", "frog", regulation = c("temperature", "water"),
      drinking_water = "hours", wet_ground = "water_available", on_lethal_dehydration = "rehydrate",
      microclimate = summer_week_climate)
  add("life_cycle_breeding_period", NULL, "steady_state", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "puberty", feeding = "stomach", temperature_voluntary_min_C = 10,
      temperature_voluntary_max_C = 30, temperature_preferred_C = 22, spawning_places = "water",
      on_lethal_dehydration = "rehydrate", microclimate = pond_climate,
      life = list(stages = list(adult = list()),
                  periods = list(breeding = list(values = in_pond, stages = "adult", day_of_year = 80:150)), day_of_year = day_of_year))
  # the same adult as an animal that can enter the pond under ice (in the pond from day 80
  # even under the ice; the adult above waits on land until the ice melts)
  add("life_cycle_breeding_under_ice", NULL, "steady_state", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "puberty", feeding = "stomach", temperature_voluntary_min_C = 10,
      temperature_voluntary_max_C = 30, temperature_preferred_C = 22, spawning_places = "water",
      on_lethal_dehydration = "rehydrate", microclimate = pond_climate,
      life = list(stages = list(adult = list()),
                  periods = list(breeding = list(values = c(in_pond, list(enters_water_under_ice = TRUE)),
                                                 stages = "adult", day_of_year = 80:150)), day_of_year = day_of_year))
  # a male of the same: the reproduction buffer released continuously (deb_reproduction),
  # in the pond in the breeding period only (spawning_places elsewhere none)
  add("life_cycle_male_breeding", NULL, "steady_state", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "puberty", feeding = "stomach", deb_reproduction = "continuous",
      temperature_voluntary_min_C = 10, temperature_voluntary_max_C = 30, temperature_preferred_C = 22,
      spawning_places = character(0), on_lethal_dehydration = "rehydrate", microclimate = pond_climate,
      life = list(stages = list(adult = list()),
                  periods = list(breeding = list(values = in_pond, stages = "adult", day_of_year = 80:150)), day_of_year = day_of_year))
  # the food density by place (f = deb_f X / (X + K)): richer at the surface than in the
  # retreats; and hourly in the pond, rich in the first half of the year, for the breeding
  # adults of the life cycle above
  add("deb_food_by_place", NULL, "steady_state", "lizard", regulation = "temperature", deb = "std", metabolism = "deb",
      deb_start = "birth", behaviour_active = "thresholds", behaviour_shelter = "thresholds",
      foraging_places = c("surface", "retreat"), deb_X = 2, deb_K = 1, deb_X_retreat = 0.01, microclimate = climate)
  add("life_cycle_food_in_water", NULL, "steady_state", "newt", regulation = c("temperature", "water"),
      deb = "std", metabolism = "deb", deb_start = "puberty", feeding = "stomach", temperature_voluntary_min_C = 10,
      temperature_voluntary_max_C = 30, temperature_preferred_C = 22, spawning_places = "water",
      deb_X = 4, deb_K = 1, deb_X_water = rep(c(20, 0.5), each = 4380),
      on_lethal_dehydration = "rehydrate", microclimate = pond_climate,
      life = list(stages = list(adult = list()),
                  periods = list(breeding = list(values = in_pond, stages = "adult", day_of_year = 80:150)), day_of_year = day_of_year))
  # the batch buffer of Pecquerie et al. (2009), filled in a breeding season from the spring
  # equinox to the summer solstice (north of the equator: days 80-172), clutches laid from
  # it; and a viviparous lizard whose pregnancies begin in that season, with lambda falling
  # with the time pregnant (NicheMapR's DEB.f), integrated in time. An adult with a full
  # buffer (40 kJ) and one egg per clutch, so that a year at Madison has clutches
  dated_climate <- climate
  dated_climate$day_of_year <- rep(1:365, each = 24)
  season <- list(deb = "std", metabolism = "deb", deb_start = "given", deb_structure_initial_cm3 = 10,
                 deb_reserve_scaled_initial = 1, deb_maturity_initial_J = 1e5, deb_reproduction_initial_J = 4e4,
                 deb_clutch_size = 1, regulation = "temperature",
                 behaviour_active = "thresholds", behaviour_shelter = "thresholds", latitude_deg = 43.07,
                 deb_batch = "pecquerie", deb_breeding_start = "spring_equinox", deb_breeding_end = "summer_solstice",
                 microclimate = dated_climate)
  do.call(add, c(list("deb_batch_season", NULL, "steady_state", "lizard"), season))
  do.call(add, c(list("deb_viviparous_transient", NULL, "transient", "lizard"), season,
                 list(deb_reproduction_mode = "viviparous", deb_lambda_change = "pregnancy",
                      on_lethal_dehydration = "rehydrate")))
  # the batch of Pecquerie et al. (2009) as they print it: the season opens when the mean
  # body temperature reaches 25 C, batches of 1000 J per cm3 of structure, lambda = 0.5, and
  # the last, smaller batch empties the buffer and closes the season; a season between two
  # days of the year (120-199) with clutches from the buffer; and a viviparous lizard that
  # breeds all year, at steady state
  adult <- season[c("deb", "metabolism", "deb_start", "deb_structure_initial_cm3", "deb_reserve_scaled_initial",
                    "deb_maturity_initial_J", "deb_reproduction_initial_J", "deb_clutch_size", "regulation",
                    "behaviour_active", "behaviour_shelter", "latitude_deg", "microclimate")]
  do.call(add, c(list("deb_batch_warm_until_empty", NULL, "transient", "lizard"), adult,
                 list(deb_batch = "pecquerie", deb_batch_size = "structure", deb_batch_J_cm3 = 1000, deb_lambda = 0.5,
                      deb_breeding_start = "warm", deb_breeding_start_C = 25, deb_breeding_end = "buffer_empty",
                      on_lethal_dehydration = "rehydrate")))
  do.call(add, c(list("deb_season_days", NULL, "steady_state", "lizard"), adult,
                 list(deb_breeding_start = "day", deb_breeding_start_day = 120, deb_breeding_end = "day",
                      deb_breeding_end_day = 200)))
  do.call(add, c(list("deb_viviparous_always_steady_state", NULL, "steady_state", "lizard"), adult,
                 list(deb_reproduction_mode = "viviparous")))
  # a nocturnal toad whose usual place is its burrow at 30 cm: by day it returns there
  add("toad_year_home_burrow", NULL, "transient", "frog", standard_mass_g = 49, regulation = c("temperature", "water"), active_periods = "night",
      microhabitat = "retreat_open_30cm", retreat_depths_cm = c(5, 10, 30, 50), temperature_voluntary_min_C = 0,
      temperature_voluntary_max_C = 38, temperature_preferred_C = 33.5, on_lethal_dehydration = "rehydrate",
      output_interval_s = 21600, microclimate = climate)
  # the wettest shelter: the newt of newt_week_behaviour; and a nocturnal frog, with the
  # NicheMapR rules at the surface and the wettest refuge, the water first
  add("newt_week_wettest_shelter", NULL, "transient", "newt", regulation = c("temperature", "water"),
      temperature_precision = 0.5, regulation_priority = "temperature", retreat_ground = c("open", "shaded"),
      retreat_depths_cm = c(5, 20, 50), shade_percent = 30, on_lethal_dehydration = "rehydrate",
      behaviour_shelter = "wettest", temperature_critical_min_C = 0, temperature_critical_max_C = 32,
      microclimate = summer_week_climate)
  add("frog_week_thresholds_wettest", NULL, "transient", "frog", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "wettest", refuges = c("water", "soil"),
      active_periods = c("twilight", "night"), retreat_ground = c("open", "shaded"),
      retreat_depths_cm = c(2.5, 10, 30), temperature_voluntary_min_C = 10, temperature_voluntary_max_C = 30,
      temperature_preferred_C = 22, temperature_basking_min_C = 10, temperature_emergence_min_C = 10,
      temperature_critical_min_C = 2, temperature_critical_max_C = 35, on_lethal_dehydration = "rehydrate",
      microclimate = water_climate)
  # behaviour that never needs to move: must equal lizard_year_open (checked by run_tests.R)
  add("lizard_year_never_moves", NULL, "transient", "lizard", regulation = "temperature",
      temperature_voluntary_min_C = -100, temperature_voluntary_max_C = 100,
      on_lethal_dehydration = "rehydrate", output_interval_s = 21600, microclimate = climate)
  # the DEB model (defaults: Eulamprus quoyii of Add-my-Pet): alone from an egg in a daily
  # cycle of body temperature, foraging 6 h a day, with and without stomach; from puberty;
  # coupled to a transient lizard; and to the threshold rules at steady state (as NicheMapR,
  # with its effective ingestion rate) and transient
  hours <- 0:(24 * 400)
  cycle <- data.frame(time_s = hours * 3600, temperature_core_C = 26 + 6 * sin(2 * pi * hours / 24),
                      foraging = as.numeric(hours %% 24 >= 9 & hours %% 24 < 15))
  add("deb_egg_cycle", cycle, "given", "lizard", deb = "std", metabolism = "deb", deb_start = "egg")
  # death from ageing at the median life span (survival below 0.5), at a constant 25 C, every
  # 6 hours for 9 years (the lizard dies at about 7.5)
  ageing_rows <- data.frame(time_s = seq(0, 9 * 365 * 86400, by = 21600), temperature_core_C = 25)
  add("deb_ageing_death", ageing_rows, "given", "lizard", deb = "std", metabolism = "deb",
      deb_ageing_death = "median")
  add("deb_egg_cycle_gut_combined", cycle, "given", "lizard", deb = "std", metabolism = "deb", deb_start = "egg", feeding = "stomach",
      deb_c_T = "tempcorr_old")
  # a bigger version of the species (deb_zoom, the covariation rules)
  add("deb_egg_cycle_zoom", cycle, "given", "lizard", deb = "std", metabolism = "deb", deb_start = "egg", deb_zoom = 1.3)
  add("deb_puberty_cycle", transform(cycle, foraging = 1), "given", "lizard", deb = "std", metabolism = "deb", deb_start = "puberty",
      deb_clutch_size = 2)
  add("lizard_week_deb", summer_week, "transient", "lizard", deb = "std", metabolism = "deb", feeding = "stomach",
      on_lethal_dehydration = "rehydrate")
  # NicheMapR's stomach (emptied at the full rate while it holds food) and its satiation at 75%
  add("lizard_week_deb_nichemapr_stomach", summer_week, "transient", "lizard", deb = "std", metabolism = "deb",
      feeding = "stomach_nichemapr", deb_del_s0 = 0.75, deb_del_s1 = 0.75, on_lethal_dehydration = "rehydrate")
  # drinking (physiology/drinking.h): at a rate where there is water after rain (a
  # synthetic rain, 6 mm one day a week) or dew (from the dew point: no dew data), with
  # behaviour; refills at given hours; a table with the water given (0.5) and its
  # hourly column; at steady state with a thirsty hydration; and in mode given
  rain_climate <- climate
  rain_climate$rainfall_mm <- rep(c(rep(0, 6 * 24), rep(0.25, 24)), length.out = length(climate$solar_global_W_m2))
  drinker <- list(regulation = c("temperature", "water"), on_lethal_dehydration = "rehydrate")
  do.call(add, c(list("lizard_year_drinking_rain_dew", NULL, "transient", "lizard"), drinker,
                 list(drinking = "rate", drinking_water = c("rain", "dew"), microclimate = rain_climate)))
  do.call(add, c(list("lizard_year_drinking_refill_hours", NULL, "transient", "lizard"), drinker,
                 list(drinking = "refill", drinking_water = "hours", drinking_hours = c(6, 7), microclimate = climate)))
  add("lizard_year_open_drinking_given", year_open, "transient", "lizard", on_lethal_dehydration = "rehydrate",
      output_interval_s = 21600, drinking = "rate", drinking_water = "given", drinking_water_available = 0.5)
  add("lizard_year_open_drinking_hourly", transform(year_open, drinking_water_available = as.numeric((time_s / 3600) %% 24 < 6)),
      "transient", "lizard", on_lethal_dehydration = "rehydrate", output_interval_s = 21600, drinking = "rate",
      drinking_water = "given")
  do.call(add, c(list("lizard_year_drinking_steady", NULL, "steady_state", "lizard"), drinker,
                 list(drinking = "rate", hydration_initial = 0.9, microclimate = climate)))
  add("frog_drinking_given_mode", transform(sample_rows, temperature_core_C = 20, hydration = 0.8),
      "given", "frog", drinking = "rate", drinking_water = "always")
  # the DEB model romoli (the metamorphosis climax and kappa(T) of Romoli et al. 2025), with
  # their parameters of Rana temporaria: alone from an egg through the climax in a daily
  # cycle of 18-26 C; coupled, a transient tadpole for a summer week; and a life cycle at
  # steady state (the newt's parameters with a climax)
  rana_romoli <- list(deb = "romoli", metabolism = "deb", deb_p_Am = 2392.05, deb_v = 0.01691,
                      deb_kap = 0.6293, deb_p_M = 1052, deb_p_T = 0, deb_E_G = 7310, deb_E_Hb = 7.095, deb_E_Hc = 37.09,
                      deb_E_Hj = 79.74, deb_E_Hp = 5.255e5, deb_h_a = 3.986e-9, deb_T_A = 5455, deb_T_AL = 0, deb_T_AH = 0,
                      deb_b_N = 40.68, deb_del_M = 0.1280, deb_kap_X = 0.8)
  romoli_cycle <- data.frame(time_s = hours[1:(24 * 60 + 1)] * 3600,
                             temperature_core_C = 22 + 4 * sin(2 * pi * hours[1:(24 * 60 + 1)] / 24), foraging = 1)
  do.call(add, c(list("deb_romoli_egg_cycle", romoli_cycle, "given", "frog"), rana_romoli, list(deb_start = "egg")))
  do.call(add, c(list("frog_week_deb_romoli", summer_week, "transient", "frog"), rana_romoli,
                 list(deb_start = "given", deb_structure_initial_cm3 = 0.003, deb_reserve_scaled_initial = 1,
                      deb_maturity_initial_J = 30, on_lethal_dehydration = "rehydrate")))
  add("lizard_year_deb_threshold_steady_state", NULL, "steady_state", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", deb = "std", metabolism = "deb", feeding = "stomach",
      microclimate = climate)
  # foraging also in the retreats and the water (amphibians feeding underground); and an
  # animal fixed in a burrow, which forages there
  add("lizard_year_deb_foraging_anywhere", NULL, "steady_state", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", deb = "std", metabolism = "deb", feeding = "stomach", foraging_places = c("surface", "retreat", "water"),
      microclimate = climate)
  burrow_summer <- year_retreat[year_retreat$time_s >= 180 * 86400 & year_retreat$time_s <= 187 * 86400, ]
  burrow_summer$time_s <- burrow_summer$time_s - burrow_summer$time_s[1]
  add("lizard_week_deb_in_burrow", burrow_summer, "transient", "lizard",
      deb = "std", metabolism = "deb", microhabitat = "retreat_shade_10cm", foraging_places = c("surface", "retreat"), temperature_voluntary_min_C = 15,
      on_lethal_dehydration = "rehydrate")
  add("lizard_year_deb_threshold_transient", NULL, "transient", "lizard", regulation = "temperature",
      behaviour_active = "thresholds", behaviour_shelter = "thresholds", deb = "std", metabolism = "deb", feeding = "stomach",
      on_lethal_dehydration = "rehydrate", output_interval_s = 21600, microclimate = climate)
  # the nodes of Tracy (1982): a shell with its own heat capacity, blood flow (heating and
  # cooling), limbs as a node of their own; transient, steady state and with behaviour
  limbs <- list(appendages = "limbs", appendage_area_fraction = 0.2, appendage_mass_fraction = 0.1,
                appendage_diameter_m = 0.008, appendage_tissue_conductance_W_K = 0.005,
                blood_flow_appendage_heating_g_kg_s = 0.5, blood_flow_appendage_cooling_g_kg_s = 0.1)
  shell <- list(thermal_layers = "core_shell", shell_mass_fraction = 0.2, shell_position = 0.5)
  blood <- list(blood_flow_heating_g_kg_s = 1, blood_flow_cooling_g_kg_s = 0.3)
  add("lizard_week_core_shell", summer_week, "transient", "lizard", thermal_layers = "core_shell",
      shell_mass_fraction = 0.2, on_lethal_dehydration = "rehydrate")
  add("lizard_week_blood_to_skin", summer_week, "transient", "lizard", blood_flow_heating_g_kg_s = 1,
      blood_flow_cooling_g_kg_s = 0.3, on_lethal_dehydration = "rehydrate")
  do.call(add, c(list("lizard_week_limbs", summer_week, "transient", "lizard"), limbs, on_lethal_dehydration = "rehydrate"))
  do.call(add, c(list("frog_week_all_nodes", summer_week, "transient", "frog"), limbs, shell, blood,
                 on_lethal_dehydration = "rehydrate"))
  do.call(add, c(list("lizard_steady_all_nodes", sample_rows, "steady_state", "lizard"), limbs, shell, blood))
  do.call(add, c(list("lizard_week_behaviour_all_nodes", NULL, "transient", "lizard"), limbs, shell, blood,
                 list(regulation = "temperature", on_lethal_dehydration = "rehydrate", microclimate = summer_week_climate)))
  # convection turbulence at the animal's height, cooled exhaled air, Brutsaert's sky and a
  # grey ground (where the environment gives no long-wave radiation)
  add("lizard_week_turbulence", summer_week, "transient", "lizard", turbulence = "kowalski_mitchell",
      height_above_ground_m = 0.02, on_lethal_dehydration = "rehydrate")
  add("frog_steady_nasal_cooling", sample_rows, "steady_state", "frog", exhaled_temperature_fraction = 0.5)
  no_longwave <- sample_rows
  no_longwave$longwave_sky_W_m2 <- NA
  no_longwave$longwave_ground_W_m2 <- NA
  add("frog_steady_brutsaert_grey_ground", no_longwave, "steady_state", "frog", sky_radiation = "brutsaert",
      ground_emissivity = 0.8)
  # the skin in the air and the submerged skin as two surfaces: the frog in water, and a
  # half-submerged lizard with a shell and blood flow
  add("frog_week_in_water_skin_by_medium", water_week, "transient", "frog", submerged_fraction = 0.8,
      hydration_initial = 0.9, skin_regions = "by_medium")
  add("lizard_week_half_submerged_skin_by_medium", water_week, "transient", "lizard", submerged_fraction = 0.5,
      skin_regions = "by_medium", thermal_layers = "core_shell", blood_flow_cooling_g_kg_s = 0.3,
      on_lethal_dehydration = "rehydrate")
  # the submerged skin in the sunlight (attenuated light; at the surface the full sunlight)
  add("frog_week_in_water_skin_by_medium_light", water_week, "transient", "frog", submerged_fraction = 0.8,
      hydration_initial = 0.9, skin_regions = "by_medium", water_light = "attenuated",
      water_light_attenuation_per_m = 3)
  # each integrator on its own (the runs above use automatic, which switches between them):
  # a stiff body (a shell) and a frog at lethal dehydration (the event located in the step)
  for (solver in c("dormand_prince", "rosenbrock")) {
    add(paste0("lizard_week_core_shell_", solver), summer_week, "transient", "lizard",
        thermal_layers = "core_shell", shell_mass_fraction = 0.2, on_lethal_dehydration = "rehydrate",
        solver = solver)
    add(paste0("frog_stop_", solver), summer_week, "transient", "frog", on_lethal_dehydration = "stop",
        solver = solver)
  }
  cases
}

# a case: a run in its mode, or one of the two calculations that are not runs
run_case <- function(case) {
  # the values of a case are of the three groups: the animal, the run and the environment
  values <- values_by_group(case$values)
  parameters <- model_parameters(case$preset, values$parameters)
  settings <- do.call(model_settings, values$settings)
  conditions <- values$environment
  if (case$mode == "geometry") {
    masses <- if (is.null(case$environment)) NULL else case$environment$standard_mass_g
    return(body_geometry(parameters, masses))
  }
  if (case$mode == "core_from_skin") {
    return(core_from_skin(model_environment(case$environment, conditions), parameters, settings))
  }
  if (!is.null(case$life)) {
    # a life cycle: the parameters of the case, changed at each stage and period
    periods <- lapply(case$life$periods, function(period) {
      model_period(period$values, stages = period$stages, days = period$day_of_year, hours = period$hours)
    })
    parameters <- do.call(model_life_cycle, c(list(parameters), case$life$stages, list(periods = periods)))
    # the days of the periods: the environment's day_of_year
    environment <- case$environment
    microclimate <- case$microclimate
    if (!is.null(microclimate)) microclimate$day_of_year <- case$life$day_of_year
    if (!is.null(environment)) environment$day_of_year <- case$life$day_of_year
    return(.run_ectophys(environment, parameters, model_settings(settings, mode = case$mode), conditions,
                         microclimate))
  }
  .run_ectophys(case$environment, parameters, model_settings(settings, mode = case$mode), conditions,
                case$microclimate)
}
