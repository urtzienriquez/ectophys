# R interface to the ectophys model.
#
#   library(NicheMapR)
#   source("path/to/ectophys/R/tracy_model.R")   # compiles the model once
#   micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, runmoist = 1, runshade = 1)
#   out <- run_model(micro, animal = "newt", shade = 50, standard_mass_g = 8)
#   plot(out$core_temperature_C, type = "l")
#
#   model_parameter_table()       # every parameter: group, default, description
#
# The model is compiled into R with Rcpp (src/apps/r_interface.cpp) the first time this file
# is sourced, and loaded from a cache afterwards; results come back to R in memory.
# Parameters are given as arguments; any parameter not given takes its default: first
# the value of the chosen animal preset ("frog", "newt" or "lizard"), otherwise the
# built-in default (Tracy's 1976 leopard frog).

.tracy_model <- new.env()

# The project directory: found from the location of this file when it is sourced.
.tracy_model$dir <- local({
  found <- NULL
  for (i in rev(seq_len(sys.nframe()))) {
    file <- sys.frame(i)$ofile
    if (!is.null(file) && basename(file) == "tracy_model.R") {
      found <- dirname(dirname(normalizePath(file)))
      break
    }
  }
  if (is.null(found)) {
    candidates <- c(".", "ectophys", "..")
    hit <- candidates[file.exists(file.path(candidates, "R", "tracy_model.R"))]
    found <- if (length(hit)) normalizePath(hit[1]) else getwd()
  }
  found
})

tracy_model_dir <- function(dir = NULL) {
  if (!is.null(dir)) {
    .tracy_model$dir <- normalizePath(dir)
    .tracy_model$table <- NULL
    load_tracy_model()
  }
  .tracy_model$dir
}

# Compiles (only when the C++ sources changed) and loads the model into R.
load_tracy_model <- function(force = FALSE) {
  if (!requireNamespace("Rcpp", quietly = TRUE)) stop("the R interface needs the Rcpp package")
  source_dir <- file.path(.tracy_model$dir, "src")
  # every module under src/ except the command-line program
  sources <- list.files(source_dir, pattern = "\\.(cpp|h)$", full.names = TRUE, recursive = TRUE)
  sources <- sources[sub(".*/src/", "", sources) != "apps/main.cpp"]
  hash <- paste(sub(".*/src/", "", sources), tools::md5sum(sources), collapse = ";")
  cache_dir <- file.path(.tracy_model$dir, ".rcpp_cache")
  dir.create(cache_dir, showWarnings = FALSE)
  stamp <- file.path(cache_dir, "source_hash.txt")
  rebuild <- force || !file.exists(stamp) || !identical(readLines(stamp, warn = FALSE), hash)
  if (rebuild) {
    message("compiling ectophys for R (only after the C++ code changes) ...")
    unlink(object_files(source_dir))
  }
  Rcpp::sourceCpp(file.path(source_dir, "apps", "r_interface.cpp"), cacheDir = cache_dir,
                  rebuild = rebuild, env = .tracy_model, showOutput = FALSE)
  unlink(object_files(source_dir))  # objects left in src/ by the build
  if (rebuild) writeLines(hash, stamp)
  .tracy_model$table <- NULL
  invisible(TRUE)
}

object_files <- function(source_dir) list.files(source_dir, pattern = "\\.o$", full.names = TRUE, recursive = TRUE)

# The options behaviour considers at one hour (day of year `doy`, `hour` 0-23) of a micro
# run, for an animal with the given core temperature and hydration that is now in
# `current_microhabitat` (and `current_shade` at the surface). `microhabitat` and `shade`
# are, as in run_model(), where it returns to. Returns a data frame
# of the options, in the order they were considered, with their predicted temperature and
# hydration at the end of the hour and their shortfalls; `chosen` marks the choice.
explain_behaviour <- function(micro, animal = c("frog", "newt", "lizard"), doy, hour,
                              core_temperature_C, hydration_level = 1,
                              current_microhabitat = "surface", current_shade = 0,
                              time_since_contact_s = 3600, microhabitat = "surface", shade = 0, ...,
                              parameters = NULL, diffuse_fraction = 0.15) {
  if (is.null(parameters)) parameters <- model_parameters(match.arg(animal))
  parameters <- set_parameters(parameters, list(shade_percent = shade, microhabitat = microhabitat))
  met <- as.data.frame(micro$metout)
  row <- which(met$DOY == doy & met$TIME / 60 == hour)
  if (length(row) != 1) stop("no single hour of micro at that doy and hour")
  soil <- soil_parameters_from_micro(micro, 1)
  values <- list(...)
  if (!is.null(soil)) parameters <- set_parameters(parameters, soil[setdiff(names(soil), names(values))])
  parameters <- set_parameters(parameters, values)
  text <- vapply(names(parameters), function(name) {
    value <- parameters[[name]]
    if (is.logical(value)) value <- tolower(as.character(value))
    if (is.numeric(value)) value <- format(value, digits = 15, scientific = FALSE, trim = TRUE)
    paste(value, collapse = ",")
  }, character(1))
  mass_kg <- hydration_level * parameters$standard_mass_g / 1000
  result <- .tracy_model$explain_behaviour_cpp(text, microclimate_for_model(micro, diffuse_fraction), row - 1,
                                               core_temperature_C, mass_kg, current_microhabitat, current_shade,
                                               time_since_contact_s)
  options <- as.data.frame(result$options)
  options$chosen <- seq_len(nrow(options)) == result$chosen
  options
}

# The command-line program (bin/ectophys), for use outside R.
tracy_model_executable <- function() file.path(tracy_model_dir(), "bin", "ectophys")
build_tracy_model <- function() {
  status <- system2("make", c("-C", shQuote(tracy_model_dir())), stdout = TRUE, stderr = TRUE)
  if (!file.exists(tracy_model_executable())) stop("build failed:\n", paste(status, collapse = "\n"))
  invisible(tracy_model_executable())
}

# ---------------------------------------------------------------------------
# parameters
# ---------------------------------------------------------------------------

# Table of every parameter: name, group, default (as text) and description.
model_parameter_table <- function() {
  if (is.null(.tracy_model$table)) .tracy_model$table <- .tracy_model$model_parameter_table_cpp()
  .tracy_model$table
}

# Converts a default written by the program into an R value (logical, numeric vector
# or character).
parse_parameter_value <- function(text) {
  if (text %in% c("true", "false")) return(text == "true")
  parts <- trimws(strsplit(text, ",", fixed = TRUE)[[1]])
  numbers <- suppressWarnings(as.numeric(parts))
  if (length(parts) > 0 && !anyNA(numbers)) return(numbers)
  text
}

# Named list of every parameter at its built-in default.
model_defaults <- function() {
  table <- model_parameter_table()
  stats::setNames(lapply(table$default, parse_parameter_value), table$name)
}

# Presets: only the values that differ from the built-in defaults (Tracy's frog).
preset_parameters <- function(preset = c("frog", "newt", "lizard")) {
  preset <- match.arg(preset)
  switch(preset,
    # Tracy's (1976) 60 g leopard frog: the built-in defaults
    frog = list(),
    # lizard-shaped body with the skin and water relations of a frog. ASSUMED values
    # (contact fraction, solar absorptivity) are placeholders for species data.
    newt = list(
      standard_mass_g = 5,
      shape = "lizard",
      contact_area_fraction = 0.2,        # ASSUMED: belly on the ground
      sun_posture = "average",
      convection = "nichemapr",
      internal_conduction = "uniform_heat_generation",
      tissue_conductivity_W_m_K = 0.5,    # NicheMapR k_flesh
      substrate_conductivity_W_m_K = 0.5,
      solar_absorptivity = 0.86,          # ASSUMED: as Tracy's frog
      skin_wet_fraction = 1,
      skin_vapour_resistance_s_m = 0,
      water_potential_model = "polynomial"),
    # the NicheMapR ectotherm defaults (NicheMapR argument names in comments)
    lizard = list(
      standard_mass_g = 40,               # Ww_g
      shape = "lizard",                   # shape = 3
      contact_area_fraction = 0.1,        # pct_cond = 10
      sun_posture = "average",            # a live NicheMapR animal: mean of normal and parallel (postur applies only to live = 0)
      view_factor = 0.76 / 0.9,           # fatosk = fatosb = 0.4: emitting area 0.4 A + 0.4 (A - A_v)
      body_density_kg_m3 = 1000,          # rho_body
      convection = "nichemapr",
      internal_conduction = "uniform_heat_generation",
      tissue_conductivity_W_m_K = 0.5,    # k_flesh
      substrate_conductivity_W_m_K = 0.5,
      specific_heat_J_kg_K = 3073,        # c_body
      solar_absorptivity = 0.85,          # alpha_max
      longwave_absorptivity = 0.95,       # epsilon
      longwave_emissivity = 0.95,
      skin_wet_fraction = 0.001,          # pct_wet = 0.1
      skin_vapour_resistance_s_m = 0,
      eye_area_fraction = 0.0003,         # pct_eyes = 0.03
      eyes_open_min_temperature_C = 17.5, # T_B_min
      eyes_open_max_temperature_C = 34,   # T_F_max
      water_potential_model = "specific_hydration",
      water_potential_full_hydration_J_kg = -707,  # psi_body
      specific_hydration_per_J_kg = 0.000304,      # spec_hyd_body
      hydraulic_conductance_warm = 0,     # no liquid uptake through the skin
      hydraulic_conductance_cold = 0,
      lethal_hydration_level = 0.65,
      # behaviour (used only with thermoregulation or hydroregulation): NicheMapR's
      # T_pref = 30, T_F_min = 24, T_F_max = 34, pct_H_R = 15 and retreats at nodes 2-10
      # are the defaults; a lizard regulates its temperature first
      regulation_priority = "temperature"))
}

# Complete parameter list: built-in defaults, then the preset, then the values given.
# Unknown names and values of the wrong type are errors.
model_parameters <- function(preset = c("frog", "newt", "lizard"), ...) {
  preset <- match.arg(preset)
  parameters <- model_defaults()
  parameters <- set_parameters(parameters, preset_parameters(preset))
  parameters <- set_parameters(parameters, list(...))
  attr(parameters, "preset") <- preset
  class(parameters) <- "tracy_parameters"
  parameters
}

# Replaces values in a parameter list, checking names and types.
set_parameters <- function(parameters, values) {
  if (length(values) == 0) return(parameters)
  if (is.null(names(values)) || any(names(values) == "")) stop("parameter values must be named")
  unknown <- setdiff(names(values), names(parameters))
  if (length(unknown) > 0) {
    hints <- vapply(unknown, function(name) {
      close <- agrep(name, names(parameters), max.distance = 0.25, value = TRUE)
      if (length(close)) sprintf("%s (did you mean %s?)", name, paste(close, collapse = ", ")) else name
    }, character(1))
    stop("unknown parameter(s): ", paste(hints, collapse = "; "),
         "\nsee model_parameter_table() for the list")
  }
  for (name in names(values)) {
    value <- values[[name]]
    default <- parameters[[name]]
    ok <- (is.logical(default) && is.logical(value) && length(value) == 1) ||
      # a list of numbers (default not a single value) may be empty, e.g. no retreats
      (is.numeric(default) && is.numeric(value) && (length(value) >= 1 || length(default) != 1) && !anyNA(value)) ||
      (is.character(default) && is.character(value) && length(value) == 1)
    if (!ok) {
      stop(sprintf("parameter %s must be %s", name,
                   if (is.logical(default)) "TRUE or FALSE"
                   else if (is.numeric(default)) "numeric" else "a single character string"))
    }
    parameters[[name]] <- value
  }
  parameters
}

print.tracy_parameters <- function(x, ...) {
  table <- model_parameter_table()
  defaults <- model_defaults()
  changed <- vapply(names(x), function(name) !identical(x[[name]], defaults[[name]]), logical(1))
  cat(sprintf("ectophys parameters (preset: %s); %d differ from the built-in defaults\n",
              attr(x, "preset"), sum(changed)))
  for (name in names(x)[changed]) {
    cat(sprintf("  %-40s %s\n", name, paste(format(x[[name]]), collapse = ", ")))
  }
  invisible(x)
}

# ---------------------------------------------------------------------------
# running the model
# ---------------------------------------------------------------------------

# Runs the model on an environment data frame (columns documented in src/io/environment.h)
# and returns the results as a data frame. `parameters` is a list from
# model_parameters(); `mode` and further named arguments change single parameters.
run_tracy_model <- function(environment = NULL, mode = NULL, ...,
                            parameters = model_parameters(), microclimate = NULL) {
  if (!inherits(parameters, "tracy_parameters")) stop("parameters must come from model_parameters()")
  extra <- list(...)
  if (!is.null(mode)) extra$mode <- mode
  parameters <- set_parameters(parameters, extra)
  values <- vapply(names(parameters), function(name) {
    value <- parameters[[name]]
    if (is.logical(value)) value <- tolower(as.character(value))
    if (is.numeric(value)) value <- format(value, digits = 15, scientific = FALSE, trim = TRUE)
    paste(value, collapse = ",")
  }, character(1))
  columns <- if (is.null(environment)) NULL else as.list(as.data.frame(environment))
  result <- .tracy_model$model_run_cpp(values, columns, microclimate)
  output <- as.data.frame(result$output)
  attr(output, "info") <- result$info
  attr(output, "parameters") <- parameters
  output
}

# Converts the output of a NicheMapR micro_* function into the model's environment, for
# one microhabitat (the environment is built by the C++ code, src/microhabitats/):
#   microhabitat: "surface" (default), or a retreat (burrow) at a soil node,
#     "retreat_open_<d>cm" under open ground or "retreat_shade_<d>cm" under shaded ground,
#     for a depth d of micro$DEP (0, 2.5, 5, 10, 15, 20, 30, 50, 100, 200 cm for
#     micro_global). In a retreat the air and the substrate are at the soil temperature of
#     the node, the humidity is that of the soil air, the air is still, and the thermal
#     radiation is that of the surrounding soil (no sun).
#   shade: percent, between micro's minimum and maximum shade (surface only). Air
#     temperature, humidity, wind, sky temperature, soil surface temperature, soil water
#     potential and soil thermal conductivity are interpolated between the minimum-shade
#     (metout, soil, ...) and maximum-shade (shadmet, shadsoil, ...) outputs, as NicheMapR
#     does; solar radiation is reduced by the shade.
#   soil_node: soil node of the substrate at the surface (1 = surface).
#   diffuse_fraction: fraction of the global solar radiation that is diffuse.
# Global radiation is split into the direct beam on a surface normal to the sun,
# S = SOLR (1 - d) / cos(z) (limited to 1367 W/m2), and scattered skylight, s = SOLR d.
# The soil hydraulic parameters of the node in contact with the animal are attached as
# attribute "soil_parameters" and used by run_model().
environment_from_micro <- function(micro, shade = 0, soil_node = 1, diffuse_fraction = 0.15,
                                   microhabitat = "surface") {
  if (!is.list(micro) || is.null(micro$metout)) stop("micro must be the output of a NicheMapR micro_* function")
  climate <- microclimate_for_model(micro, diffuse_fraction)
  result <- .tracy_model$microhabitat_environment_cpp(climate, microhabitat, shade, soil_node - 1)
  met <- as.data.frame(micro$metout)
  environment <- data.frame(doy = met$DOY, hour = met$TIME / 60, result$columns)
  if (inherits(micro$dates, "POSIXt") && length(micro$dates) == nrow(environment)) {
    environment <- cbind(date = micro$dates, environment)
  }
  attr(environment, "soil_parameters") <- soil_parameters_from_micro(micro, result$soil_node + 1)
  environment
}

# The Campbell soil hydraulic parameters of a soil node (1 = surface) of a micro output,
# as model parameters (NULL if the micro run has none).
soil_parameters_from_micro <- function(micro, node) {
  if (is.null(micro$KS)) return(NULL)
  list(soil_hydraulics = "campbell",
       soil_air_entry_potential_J_kg = -abs(micro$PE[node]),
       soil_campbell_b = micro$BB[node],
       soil_saturated_conductivity_kg_s_m3 = micro$KS[node],
       soil_bulk_density_Mg_m3 = micro$BD[node],
       soil_mineral_density_Mg_m3 = micro$DD[node])
}

# The microclimate of a NicheMapR micro_* output as the C++ code reads it (the names
# of src/microhabitats/microhabitats.h; soil profiles as hour x node matrices).
microclimate_for_model <- function(micro, diffuse_fraction = 0.15) {
  met <- as.data.frame(micro$metout)
  hours <- nrow(met)
  day <- rep(seq_len(ceiling(hours / 24)), each = 24)[seq_len(hours)]
  per_hour <- function(values, default) {
    if (is.null(values)) values <- default
    rep_len(values, max(day))[day]
  }
  nodes <- function(name, scale = 1) {
    if (is.null(micro[[name]])) return(NULL)
    unname(as.matrix(micro[[name]])[, -(1:2), drop = FALSE]) * scale
  }
  weather <- function(table) {
    if (is.null(table)) return(NULL)
    table <- as.data.frame(table)
    list(air_temperature_C = table$TALOC, relative_humidity_percent = table$RHLOC,
         wind_speed_m_s = table$VLOC, sky_temperature_C = table$TSKYC)
  }
  side <- function(prefix, met_table, soil, humid, pot, tcond) {
    values <- c(weather(met_table),
                list(soil_temperature_C = nodes(soil),
                     soil_air_relative_humidity_percent = nodes(humid, 100),  # fraction in NicheMapR
                     soil_water_potential_J_kg = nodes(pot),
                     soil_thermal_conductivity_W_m_K = nodes(tcond)))
    values <- values[!vapply(values, is.null, logical(1))]
    stats::setNames(values, paste0(prefix, names(values)))
  }
  c(list(minimum_shade_percent = per_hour(micro$minshade, 0),
         maximum_shade_percent = per_hour(micro$maxshade, 0),
         global_solar_W_m2 = met$SOLR, zenith_angle_deg = met$ZEN,
         elevation_m = if (is.null(micro$elev)) 0 else micro$elev,
         ground_reflectivity = if (is.null(micro$REFL)) 0.2 else micro$REFL,
         diffuse_fraction = diffuse_fraction,
         depths_cm = if (is.null(micro$DEP)) numeric(0) else micro$DEP),
    side("open_", micro$metout, "soil", "humid", "soilpot", "tcond"),
    side("shaded_", micro$shadmet, "shadsoil", "shadhumid", "shadpot", "shadtcond"))
}

# Runs the model and returns a data frame (one row per hour of the input):
#   x: NicheMapR micro output, or an environment data frame (see environment_from_micro)
#   animal: preset, "frog", "newt" or "lizard"
#   shade: percent shade (only when x is a micro output)
#   microhabitat: "surface", or a retreat, e.g. "retreat_shade_10cm" (only when x is a
#     micro output; see environment_from_micro)
#   mode: "transient" (default) or "steady_state"
#   ...: parameter values, e.g. standard_mass_g = 8 (see model_parameter_table())
#   parameters: a full parameter list from model_parameters() instead of animal and ...
# The soil hydraulic properties of the micro site are used unless given in `...`.
# The result has columns doy, hour (and date when micro has calendar dates), the
# temperatures, every heat flux (W) and water flux (g/min) with cumulative totals.
run_model <- function(x, animal = c("frog", "newt", "lizard"), shade = 0, mode = "transient", ...,
                      parameters = NULL, soil_node = 1, diffuse_fraction = 0.15,
                      microhabitat = "surface") {
  values <- list(...)
  if (is.null(parameters)) parameters <- model_parameters(match.arg(animal))
  parameters <- set_parameters(parameters, list(shade_percent = shade, microhabitat = microhabitat))
  regulating <- isTRUE(set_parameters(parameters, values)$thermoregulation) ||
                isTRUE(set_parameters(parameters, values)$hydroregulation)
  if (regulating) {
    # behaviour: the model builds the microhabitats from the microclimate itself
    if (is.data.frame(x)) stop("behaviour needs a NicheMapR micro output, from which the microhabitats are built")
    if (soil_node != 1) stop("with behaviour the substrate at the surface is the surface node (soil_node = 1)")
    met <- as.data.frame(x$metout)
    environment <- data.frame(doy = met$DOY, hour = met$TIME / 60, time_s = (seq_len(nrow(met)) - 1) * 3600)
    if (inherits(x$dates, "POSIXt") && length(x$dates) == nrow(met)) environment <- cbind(date = x$dates, environment)
    soil <- soil_parameters_from_micro(x, 1)
    climate <- microclimate_for_model(x, diffuse_fraction)
  } else {
    environment <- if (is.data.frame(x)) x else environment_from_micro(x, shade, soil_node, diffuse_fraction, microhabitat)
    soil <- attr(environment, "soil_parameters")
    climate <- NULL
  }
  if (!is.null(soil)) parameters <- set_parameters(parameters, soil[setdiff(names(soil), names(values))])
  output <- run_tracy_model(if (regulating) NULL else environment, mode = mode,
                            parameters = set_parameters(parameters, values), microclimate = climate)
  # calendar columns of the input, matched by time (NA for a final row between input
  # times, e.g. the time of lethal dehydration)
  index <- match(output$time_s, environment$time_s)
  for (name in intersect(c("date", "doy", "hour"), names(environment))) {
    output[[name]] <- environment[[name]][index]
  }
  if (regulating) {
    output$microhabitat <- ifelse(is.na(output$retreat_depth_cm), "surface",
                                  paste0("retreat_", ifelse(output$retreat_under_shade == 1, "shade", "open"), "_",
                                         format(output$retreat_depth_cm, trim = TRUE, drop0trailing = TRUE), "cm"))
    output$active <- output$active == 1
  }
  info <- attr(output, "info")
  used <- attr(output, "parameters")
  first <- intersect(c("date", "doy", "hour", "time_s"), names(output))
  output <- output[, c(first, setdiff(names(output), first))]
  attr(output, "info") <- info
  attr(output, "parameters") <- used
  if (identical(unname(info["stopped_early"]), "true")) {
    message(sprintf("the run stopped at lethal dehydration after %.1f h; use on_lethal_dehydration = \"rehydrate\" to continue",
                    as.numeric(info[["stop_time_s"]]) / 3600))
  }
  output
}

# Tracy's units -> SI
cal_cm2_min_to_W_m2 <- function(x) x * 4.184 / (1e-4 * 60)
cm_s_to_m_s <- function(x) x / 100
millibar_to_J_kg <- function(x) x * 0.1
g_cm_min_mb_to_kg_s_m3 <- function(x) x * 1e-3 / (1e-2 * 60 * 0.1)
cm2_min_to_m2_s <- function(x) x * 1e-4 / 60
blackbody_W_m2 <- function(temperature_C) 5.670367e-8 * (temperature_C + 273.15)^4

# Relative humidity (%) from dry- and wet-bulb temperatures (psychrometer equation of
# NicheMapR WETAIR).
relative_humidity_from_wet_bulb <- function(dry_bulb_C, wet_bulb_C, pressure_Pa = 101325) {
  saturation <- function(t) {   # NicheMapR VAPPRS, t > 0 C
    tk <- t + 273.16
    log_e <- -7.90298 * (373.16 / tk - 1) + 5.02808 * log10(373.16 / tk) -
      1.3816e-7 * (10^(11.344 * (1 - tk / 373.16)) - 1) +
      8.1328e-3 * (10^(-3.49149 * (373.16 / tk - 1)) - 1) + log10(1013.246)
    100 * 10^log_e
  }
  vapour <- saturation(wet_bulb_C) - 0.000660 * (1 + 0.00115 * wet_bulb_C) * pressure_Pa *
    (dry_bulb_C - wet_bulb_C)
  100 * vapour / saturation(dry_bulb_C)
}

# compile (first time only) and load the model
load_tracy_model()
