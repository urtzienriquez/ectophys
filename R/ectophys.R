# R interface to the ectophys model.
#
#   library(NicheMapR)
#   source("path/to/ectophys/R/ectophys.R")   # compiles the model once
#   micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, runmoist = 1, runshade = 1)
#   site <- model_environment(micro)                                  # the environment
#   newt <- model_parameters("newt", standard_mass_g = 8)             # the animal
#   run <- model_settings(mode = "steady_state", regulation = "temperature")  # the run
#   out <- run_model(site, newt, run)
#   plot(out$temperature_core_C, type = "l")
#
#   model_values()       # every value: kind, type, group, default, description
#
# The model is compiled into R with Rcpp (src/apps/r_interface.cpp) the first time this file
# is sourced, and loaded from a cache afterwards; results come back to R in memory.
# A run is run_model(environment, parameters, settings), three objects built by their
# constructors, model_environment(), model_parameters() (or model_life_cycle()) and
# model_settings(), each from what it starts from and the changes to it. Any value not
# given takes its built-in default (for the animal, Tracy's 1976 leopard frog). Names that
# start with a dot are internal.
.ectophys <- new.env()

# The project directory: found from the location of this file when it is sourced.
.ectophys$dir <- local({
  found <- NULL
  for (i in rev(seq_len(sys.nframe()))) {
    file <- sys.frame(i)$ofile
    if (!is.null(file) && basename(file) == "ectophys.R") {
      found <- dirname(dirname(normalizePath(file)))
      break
    }
  }
  if (is.null(found)) {
    candidates <- c(".", "ectophys", "..")
    hit <- candidates[file.exists(file.path(candidates, "R", "ectophys.R"))]
    found <- if (length(hit)) normalizePath(hit[1]) else getwd()
  }
  found
})

ectophys_dir <- function(dir = NULL) {
  if (!is.null(dir)) {
    .ectophys$dir <- normalizePath(dir)
    .ectophys$table <- NULL
    .ectophys$defaults <- list()
    load_ectophys()
  }
  .ectophys$dir
}

# Compiles (only when the C++ sources changed) and loads the model into R.
load_ectophys <- function(force = FALSE) {
  if (!requireNamespace("Rcpp", quietly = TRUE)) stop("the R interface needs the Rcpp package")
  source_dir <- file.path(.ectophys$dir, "src")
  # every module under src/ except the command-line program
  sources <- list.files(source_dir, pattern = "\\.(cpp|h)$", full.names = TRUE, recursive = TRUE)
  sources <- sources[sub(".*/src/", "", sources) != "apps/main.cpp"]
  hash <- paste(sub(".*/src/", "", sources), tools::md5sum(sources), collapse = ";")
  cache_dir <- file.path(.ectophys$dir, ".rcpp_cache")
  dir.create(cache_dir, showWarnings = FALSE)
  stamp <- file.path(cache_dir, "source_hash.txt")
  rebuild <- force || !file.exists(stamp) || !identical(readLines(stamp, warn = FALSE), hash)
  if (rebuild) {
    message("compiling ectophys for R (only after the C++ code changes) ...")
    unlink(object_files(source_dir))
  }
  Rcpp::sourceCpp(file.path(source_dir, "apps", "r_interface.cpp"), cacheDir = cache_dir,
                  rebuild = rebuild, env = .ectophys, showOutput = FALSE)
  unlink(object_files(source_dir))  # objects left in src/ by the build
  if (rebuild) writeLines(hash, stamp)
  .ectophys$table <- NULL
  .ectophys$defaults <- list()
  invisible(TRUE)
}

object_files <- function(source_dir) list.files(source_dir, pattern = "\\.o$", full.names = TRUE, recursive = TRUE)

# The options behaviour considers at one hour (day of year `doy`, `hour` 0-23) of a micro
# run, for an animal with the given core temperature and hydration that is now in
# `current_microhabitat` (and `current_shade` at the surface). `microhabitat` and `shade`
# are, as in run_model(), where it returns to. Returns a data frame
# of the options, in the order they were considered, with their predicted temperature and
# The command-line program (bin/ectophys), for use outside R.
ectophys_executable <- function() file.path(ectophys_dir(), "bin", "ectophys")
build_ectophys <- function() {
  status <- system2("make", c("-C", shQuote(ectophys_dir())), stdout = TRUE, stderr = TRUE)
  if (!file.exists(ectophys_executable())) stop("build failed:\n", paste(status, collapse = "\n"))
  invisible(ectophys_executable())
}

# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# the three objects of a run: parameters, settings and environment
# ---------------------------------------------------------------------------
# Every value of the model is of one of three kinds (column kind of model_values()):
#   parameters   the animal: body, skin, physiology, thermal and water limits, behavioural
#                strategy, DEB parameters                                 model_parameters()
#   settings     how the model runs: which processes are on and how they are computed
#                (regulation, deb, drinking, metabolism, feeding, ...), the starting state,
#                the solver, what to do at events                         model_settings()
#   environment  the site: a NicheMapR micro output or an environment table, and what it
#                does not give (soil, pond, food, water to drink, ...)    model_environment()
# The three are built the same way: the first argument is what to start from, and every
# argument after it is a change, name = value or a list of them, applied from left to
# right. A value not given keeps its built-in default. run_model() runs the three objects
# as they are.

# Table of every value of the model: name, kind (parameters, settings or environment),
# type (number, numbers, flag, text or texts, a list of names), group, default (as text)
# and description; of one kind only if `kind` is given.
model_values <- function(kind = NULL) {
  if (is.null(.ectophys$table)) .ectophys$table <- .ectophys$model_parameter_table_cpp()
  table <- .ectophys$table
  if (is.null(kind)) table else table[table$kind == match.arg(kind, c("parameters", "settings", "environment")), ]
}

# Named list of the built-in defaults (of one kind if `kind` is given).
model_defaults <- function(kind = NULL) {
  key <- if (is.null(kind)) "all" else kind
  if (is.null(.ectophys$defaults[[key]])) {
    table <- model_values(kind)
    .ectophys$defaults[[key]] <- stats::setNames(Map(.parse_value, table$default, table$type), table$name)
  }
  .ectophys$defaults[[key]]
}

# The presets of the animal: files presets/<name>.txt of the model folder.
model_presets <- function() {
  sub("\\.txt$", "", list.files(file.path(.ectophys$dir, "presets"), pattern = "\\.txt$"))
}

# The parameters of the animal. The first argument is what to start from: a preset name
# (model_presets(): "frog", "newt", "lizard"), a file of "key = value" lines (the format of
# the presets and of the command-line program) or another model_parameters() object;
# nothing = the built-in defaults (Tracy's 1976 leopard frog). The other arguments are the
# changes, name = value or lists of them, from left to right:
#   newt <- model_parameters("newt", standard_mass_g = 8)
#   small_newt <- model_parameters(newt, standard_mass_g = 2)
model_parameters <- function(...) {
  .construct("parameters", list(...), .labels(substitute(list(...))))
}

# The settings of the run. The first argument is what to start from, another
# model_settings() object or a file of "key = value" lines; nothing = the built-in
# defaults. The other arguments are the changes:
#   model_settings(mode = "steady_state", deb = "std", regulation = c("temperature", "water"))
model_settings <- function(...) {
  .construct("settings", list(...), .labels(substitute(list(...))))
}

# The environment of the run. The first argument is what to start from: a NicheMapR micro
# output (runs with behaviour need one), an environment data frame (the columns of
# src/io/environment.h) or another model_environment() object; nothing = only the
# conditions, for run_deb(). The other arguments are the conditions it does not give
# (model_values("environment")), name = value or lists of them; each one value or, where it
# changes in time, one per hour (food deb_X..., water to drink drinking_water_available,
# the pond from pond_from_soil(), or a run of aquaclim, run_aqua(), whose pond is taken from it):
#   site <- model_environment(micro, pond_from_soil(micro, depth_cm = 50), deb_X_water = 20)
# The soil hydraulic parameters of a micro output are taken from it unless given.
model_environment <- function(...) {
  arguments <- list(...)
  labels <- .labels(substitute(list(...)))
  # a run of aquaclim (run_aqua(), a data frame of its hourly output) after the start is the pond
  for (k in seq_along(arguments)[-1]) if (.is_aqua_run(arguments[[k]])) arguments[[k]] <- .pond_from_aqua(arguments[[k]])
  named <- if (is.null(names(arguments))) rep(FALSE, length(arguments)) else names(arguments) != ""
  first <- if (length(arguments) && !named[1]) arguments[[1]] else NULL
  base <- NULL
  if (inherits(first, "ectophys_environment") || is.data.frame(first) || (is.list(first) && !is.null(first$metout))) {
    base <- first
    arguments <- arguments[-1]
    labels <- labels[-1]
  }
  if (inherits(base, "ectophys_environment")) {
    data <- base$data
    start <- base$conditions
  } else {
    data <- base
    start <- list()
  }
  values <- .build_values("environment", NULL, c(list(start), arguments), c("conditions", labels), "")
  conditions <- .unclass_values(values)[attr(values, "source") != "default"]
  structure(list(data = data, conditions = conditions), class = "ectophys_environment")
}

# A run of aquaclim: the data frame of run_aqua(), with the depth and the temperatures at
# fractions of the depth.
.is_aqua_run <- function(x) is.data.frame(x) && all(c("depth_m", "temperature_0_C", "temperature_100_C") %in% names(x))

# The pond of a run of aquaclim as conditions: the water at the surface and the bottom, the
# depth (cm) and the temperature at every fraction of the depth (an hour x points matrix).
.pond_from_aqua <- function(run) {
  profile <- as.matrix(run[grep("^temperature_[0-9]+_C$", names(run))])
  dimnames(profile) <- NULL
  list(temperature_water_surface_C = profile[, 1], temperature_water_bottom_C = profile[, ncol(profile)],
       water_depth_cm = run$depth_m * 100, temperature_water_profile_C = profile)
}

# ---- the building of the three objects (internal) ----

# The first argument of a constructor is what it starts from when it is not named and is a
# name (a preset or a file) or an object of the kind; every other argument is a change. (A
# list is always a change, wherever it is.)
.construct <- function(kind, arguments, labels) {
  named <- if (is.null(names(arguments))) rep(FALSE, length(arguments)) else names(arguments) != ""
  first_is_base <- length(arguments) > 0 && !named[1] &&
    (is.character(arguments[[1]]) || inherits(arguments[[1]], .classes[[kind]]))
  if (!first_is_base) return(.build_values(kind, NULL, arguments, labels, ""))
  .build_values(kind, arguments[[1]], arguments[-1], labels[-1], labels[1])
}

# A value written as text (by the program, or in a file; lists comma-separated) as an R
# value of its `type` (column type of model_values()); without a type (an unknown name), a
# guess.
.parse_value <- function(text, type = NULL) {
  text <- trimws(text)
  parts <- if (text == "") character(0) else trimws(strsplit(text, ",", fixed = TRUE)[[1]])
  parts <- parts[parts != ""]
  if (is.null(type) || is.na(type)) {
    numbers <- suppressWarnings(as.numeric(parts))
    type <- if (text %in% c("true", "false")) "flag" else if (length(parts) > 0 && !anyNA(numbers)) "numbers" else "text"
  }
  switch(type,
         flag = if (text %in% c("true", "TRUE")) TRUE else if (text %in% c("false", "FALSE")) FALSE else NA,
         number = , numbers = suppressWarnings(as.numeric(parts)),
         texts = parts,
         text)
}

# A file of "key = value" lines ("#" starts a comment) as a named list.
.read_value_file <- function(path) {
  lines <- sub("#.*$", "", readLines(path, warn = FALSE))
  lines <- trimws(lines[trimws(lines) != ""])
  if (!all(grepl("=", lines, fixed = TRUE))) stop(path, ": every line must be key = value", call. = FALSE)
  keys <- trimws(sub("=.*$", "", lines))
  table <- model_values()
  types <- table$type[match(keys, table$name)]
  values <- lapply(seq_along(lines), function(i) .parse_value(sub("^[^=]*=", "", lines[i]), types[i]))
  stats::setNames(values, keys)
}

.constructor <- c(parameters = "model_parameters()", settings = "model_settings()",
                  environment = "model_environment()")
.classes <- c(parameters = "ectophys_parameters", settings = "ectophys_settings",
              environment = "ectophys_conditions")

# Checks values of a kind (names, kind and type) and returns them.
.check_values <- function(values, kind, label) {
  if (length(values) == 0) return(values)
  if (is.null(names(values)) || any(names(values) == "")) stop(label, ": values must be named", call. = FALSE)
  repeated <- unique(names(values)[duplicated(names(values))])
  if (length(repeated) > 0) stop(label, ": given more than once: ", paste(repeated, collapse = ", "), call. = FALSE)
  table <- model_values()
  what <- c(parameters = "a parameter of the animal", settings = "a setting of the run",
            environment = "a condition of the environment")
  for (name in names(values)) {
    other <- table$kind[table$name == name]
    if (length(other) == 0) {
      close <- agrep(name, table$name, max.distance = 0.25, value = TRUE)
      close <- utils::head(close[order(utils::adist(name, close))], 5)
      stop(label, ": unknown name ", name,
           if (length(close)) paste0(" (did you mean ", paste(close, collapse = ", "), "?)"),
           "; see model_values()", call. = FALSE)
    }
    if (other != kind) {
      stop(label, ": ", name, " is ", what[[other]], ", not ", what[[kind]], ": give it in ", .constructor[[other]],
           call. = FALSE)
    }
    value <- values[[name]]
    type <- table$type[table$name == name]
    # a list (numbers, texts) may be empty, e.g. no refuges
    ok <- switch(type,
                 flag = is.logical(value) && length(value) == 1 && !is.na(value),
                 number = is.numeric(value) && length(value) >= 1 && !anyNA(value),
                 numbers = is.numeric(value) && !anyNA(value),
                 text = is.character(value) && length(value) == 1 && !is.na(value),
                 texts = is.character(value) && !anyNA(value))
    if (!ok) {
      stop(sprintf("%s: %s must be %s", label, name,
                   switch(type, flag = "TRUE or FALSE", number = "numeric", numbers = "a numeric vector",
                          text = "a single character string", texts = "a character vector (of names)")),
           call. = FALSE)
    }
  }
  values
}

# The values of one kind: the built-in defaults, then `base` (an object of the kind, a
# preset name for the parameters, or a file), then the changes (name = value or lists of
# them) from left to right, with attribute "source": where each value came from (default,
# a preset, a file, a list, or "given" for name = value).
.build_values <- function(kind, base, changes, labels, base_label) {
  class_name <- .classes[[kind]]
  values <- model_defaults(kind)
  source <- stats::setNames(rep("default", length(values)), names(values))
  apply_values <- function(new, label, new_source = NULL) {
    new <- .check_values(new, kind, paste0(.constructor[[kind]], " ", label))
    values[names(new)] <<- new
    source[names(new)] <<- if (is.null(new_source)) label else new_source[names(new)]
  }
  if (!is.null(base)) {
    if (inherits(base, class_name)) {
      apply_values(.unclass_values(base), base_label, attr(base, "source"))
    } else if (is.character(base) && length(base) == 1) {
      preset <- file.path(.ectophys$dir, "presets", paste0(base, ".txt"))
      if (kind == "parameters" && file.exists(preset)) {
        apply_values(.read_value_file(preset), base)
      } else if (file.exists(base)) {
        apply_values(.read_value_file(base), basename(base))
      } else {
        stop(.constructor[[kind]], ": no ", if (kind == "parameters") "preset or ", "file ", base,
             if (kind == "parameters") paste0(" (presets: ", paste(model_presets(), collapse = ", "), ")"),
             call. = FALSE)
      }
    } else {
      stop(.constructor[[kind]], ": the first argument is what to start from: ",
           if (kind == "parameters") "a preset name, ", "a file of key = value lines or a ", .constructor[[kind]],
           " object; the changes come after it", call. = FALSE)
    }
  }
  named <- if (is.null(names(changes))) rep("", length(changes)) else names(changes)
  for (i in seq_along(changes)) {
    change <- changes[[i]]
    if (named[i] != "") {
      apply_values(changes[i], "given")
    } else if (is.list(change) && !inherits(change, c(.classes, "ectophys_environment", "ectophys_life_cycle"))) {
      apply_values(change, labels[i])
    } else {
      stop(.constructor[[kind]], ": after the first argument give the changes, name = value or lists of them",
           if (inherits(change, .classes)) " (an object can only be the first argument)", call. = FALSE)
    }
  }
  attr(values, "source") <- source
  class(values) <- class_name
  values
}

.unclass_values <- function(x) {
  values <- unclass(x)
  attributes(values) <- list(names = names(x))
  values
}

# The text of an argument and of the arguments of a call, as labels of where values came from.
.label <- function(expression) {
  if (is.null(expression)) return("")
  if (is.character(expression)) return(expression)
  text <- paste(deparse(expression, width.cutoff = 60), collapse = " ")
  if (nchar(text) > 40) paste0(substr(text, 1, 37), "...") else text
}
.labels <- function(call) vapply(as.list(call)[-1], .label, character(1))

# Values of any kind split by kind: list(parameters, settings, environment), each a named
# list (for values that come together, e.g. the regression cases).
.values_by_kind <- function(values) {
  table <- model_values()
  kind <- stats::setNames(table$kind, table$name)[names(values)]
  unknown <- names(values)[is.na(kind)]
  if (length(unknown) > 0) stop("unknown name(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  lapply(c(parameters = "parameters", settings = "settings", environment = "environment"),
         function(k) values[kind == k])
}

.is_micro <- function(environment) !is.null(environment$data) && !is.data.frame(environment$data)

# A value of the environment: the condition given, or its default.
.condition <- function(environment, name) {
  value <- environment$conditions[[name]]
  if (is.null(value)) model_defaults("environment")[[name]] else value
}

# A value as short text: a long vector (e.g. hourly) as its length and range.
.value_text <- function(value) {
  if (length(value) == 0) return("(none)")
  if (length(value) > 6 && is.numeric(value)) return(sprintf("%d values, %s to %s", length(value),
                                                             format(min(value)), format(max(value))))
  paste(format(value), collapse = ", ")
}

.print_values <- function(x, title) {
  source <- attr(x, "source")
  changed <- names(x)[source[names(x)] != "default"]
  cat(sprintf("%s: %d of %d set, the rest at the built-in defaults\n", title, length(changed), length(x)))
  for (name in changed) {
    cat(sprintf("  %-38s %-24s [%s]\n", name, .value_text(x[[name]]), source[[name]]))
  }
  invisible(x)
}
print.ectophys_parameters <- function(x, ...) .print_values(x, "ectophys parameters (the animal)")
print.ectophys_settings <- function(x, ...) .print_values(x, "ectophys settings (the run)")
print.ectophys_environment <- function(x, ...) {
  cat("ectophys environment:", if (is.null(x$data)) "conditions only" else if (.is_micro(x)) "a NicheMapR micro output" else
      sprintf("a data frame of %d rows", nrow(x$data)), "\n")
  for (name in names(x$conditions)) {
    cat(sprintf("  %-38s %s\n", name, .value_text(x$conditions[[name]])))
  }
  invisible(x)
}

# ---------------------------------------------------------------------------
# life cycles: stages and periods
# ---------------------------------------------------------------------------

.life_stages <- c("embryo", "larva", "juvenile", "adult")

# A life cycle: the animal (model_parameters()) and how it differs at each stage of its
# life, which the energy budget sets from its maturity (deb = "std" or "romoli" in the
# settings): embryo (E_H < E_Hb), larva (E_Hb <= E_H < E_Hj, with deb_E_Hj > 0), juvenile
# (up to E_Hp) and adult. Each stage is a list of changes to the animal (NULL: the animal
# as it is). `periods`: a named list of model_period(), times of the year (or any hours) in
# which the animal has other values, e.g. adults in the pond in the breeding season; every
# hour the animal is the first period that holds, otherwise its stage. All share the
# settings, the environment and the parameters of the energy budget (deb_*).
#   model_life_cycle(frog, larva = list(microhabitat = "water"),
#                    periods = list(breeding = model_period(list(microhabitat = "water"),
#                                                           stages = "adult", doy = 60:120)))
model_life_cycle <- function(animal, embryo = NULL, larva = NULL, juvenile = NULL, adult = NULL, periods = list()) {
  if (!inherits(animal, "ectophys_parameters")) stop("model_life_cycle: the first argument is the animal, from model_parameters()", call. = FALSE)
  changes <- list(embryo = embryo, larva = larva, juvenile = juvenile, adult = adult)
  with_changes <- function(name, values) {
    if (is.null(values)) return(animal)
    if (!is.list(values) || inherits(values, c(.classes, "ectophys_life_cycle"))) {
      stop("model_life_cycle: ", name, " must be a list of the changes to the animal, e.g. list(microhabitat = \"water\")",
           call. = FALSE)
    }
    .build_values("parameters", animal, list(values), name, "animal")
  }
  stages <- Map(with_changes, .life_stages, changes)
  if (length(periods) && (is.null(names(periods)) || any(names(periods) == ""))) stop("model_life_cycle: the periods must be named", call. = FALSE)
  for (name in names(periods)) {
    if (!inherits(periods[[name]], "ectophys_period")) stop("model_life_cycle: period ", name, " must come from model_period()", call. = FALSE)
    periods[[name]]$parameters <- with_changes(paste("period", name), periods[[name]]$changes)
  }
  structure(list(animal = animal, stages = stages, given = names(changes)[!vapply(changes, is.null, logical(1))],
                 periods = periods), class = "ectophys_life_cycle")
}

# A period of a life cycle: the changes to the animal (a list) in some hours, the days of
# the year `doy` and/or the hours (`hours`, TRUE or FALSE for every hour of the
# environment: any schedule), at the stages `stages` (NULL = all; needs deb).
model_period <- function(changes, stages = NULL, doy = NULL, hours = NULL) {
  if (!is.list(changes) || inherits(changes, c(.classes, "ectophys_life_cycle"))) {
    stop("model_period: the first argument is a list of the changes to the animal, e.g. list(microhabitat = \"water\")", call. = FALSE)
  }
  if (is.null(doy) && is.null(hours)) stop("model_period: give the days of the year (doy) or the hours", call. = FALSE)
  if (!is.null(stages) && !all(stages %in% .life_stages)) stop("model_period: stages must be among ", paste(.life_stages, collapse = ", "), call. = FALSE)
  if (!is.null(hours) && (!is.logical(hours) || anyNA(hours))) stop("model_period: hours must be TRUE or FALSE for every hour", call. = FALSE)
  structure(list(changes = changes, stages = stages, doy = doy, hours = hours), class = "ectophys_period")
}

print.ectophys_life_cycle <- function(x, ...) {
  cat("ectophys life cycle\n")
  cat("  stages with changes to the animal:", if (length(x$given)) paste(x$given, collapse = ", ") else "none", "\n")
  for (name in names(x$periods)) {
    period <- x$periods[[name]]
    cat(sprintf("  period %s: %s%s\n", name,
                if (!is.null(period$doy)) paste0("days ", min(period$doy), "-", max(period$doy)) else "given hours",
                if (!is.null(period$stages)) paste0(", stages ", paste(period$stages, collapse = ", ")) else ""))
  }
  invisible(x)
}

# The life cycle as the C++ code reads it, for an environment whose hours have the days of
# the year `doy`: the values of every stage and period as text, and the hours of each period.
.life_cycle_text <- function(cycle, settings, conditions, doy) {
  periods <- lapply(names(cycle$periods), function(name) {
    period <- cycle$periods[[name]]
    hours <- rep(TRUE, length(doy))
    if (!is.null(period$doy)) {
      if (is.null(doy)) stop("period ", name, ": days of the year need an environment with doy", call. = FALSE)
      hours <- hours & doy %in% period$doy
    }
    if (!is.null(period$hours)) {
      if (length(period$hours) != length(doy)) stop("period ", name, ": hours must have one value per hour of the environment (", length(doy), ")", call. = FALSE)
      hours <- hours & period$hours
    }
    list(name = name, parameters = .parameter_text(.full_values(period$parameters, settings, conditions)),
         hours = as.numeric(hours), stages = if (is.null(period$stages)) character(0) else period$stages)
  })
  list(stages = lapply(cycle$stages, function(stage) .parameter_text(.full_values(stage, settings, conditions))),
       periods = periods)
}

# ---------------------------------------------------------------------------
# running the model
# ---------------------------------------------------------------------------

# Runs the model and returns a data frame, one row per hour of the environment (or per
# output_interval_s). It takes the three objects as they are:
#   environment: model_environment() of a NicheMapR micro output or an environment table
#   parameters:  the animal, model_parameters(), or a life cycle, model_life_cycle()
#   settings:    the run, model_settings(): the mode ("transient", "steady_state" or
#                "given"), the energy budget (deb) and behaviour (regulation; needs a micro
#                output) combine freely; without behaviour the animal stays in its usual
#                place, the parameters microhabitat (and shade_percent at the surface,
#                water_depth_fraction in water)
# The result has columns doy, hour (and date when micro has calendar dates), the
# temperatures, every heat flux (W) and water flux (g/min), the water exchanged since the
# start (g), and with the energy budget its state and fluxes.
run_model <- function(environment, parameters, settings) {
  .check_run(environment, parameters, settings, "run_model")
  if (is.null(environment$data)) stop("run_model: the environment has no weather: model_environment(micro) or model_environment(a table)", call. = FALSE)
  cycle <- inherits(parameters, "ectophys_life_cycle")
  regulating <- length(settings$regulation) > 0
  # with behaviour, or a life cycle from a micro output: the model builds the places of
  # the microclimate itself (each stage and period has its usual place)
  places <- regulating || (cycle && .is_micro(environment))
  if (places && !.is_micro(environment)) stop("run_model: behaviour needs a NicheMapR micro output, from which the places are built", call. = FALSE)
  if (places && .condition(environment, "substrate_soil_node") != 1) {
    stop("run_model: with behaviour the substrate at the surface is the surface node (substrate_soil_node = 1)", call. = FALSE)
  }
  climate <- NULL
  if (.is_micro(environment)) {
    micro <- environment$data
    met <- as.data.frame(micro$metout)
    table <- data.frame(doy = met$DOY, hour = met$TIME / 60, time_s = (seq_len(nrow(met)) - 1) * 3600)
    if (inherits(micro$dates, "POSIXt") && length(micro$dates) == nrow(met)) table <- cbind(date = micro$dates, table)
    if (places) {
      soil_node <- 1
      climate <- .microclimate_from_micro(micro, .condition(environment, "solar_diffuse_fraction"), .pond(environment))
    } else {
      usual <- parameters
      table <- .environment_from_micro(environment, usual$shade_percent, usual$microhabitat, usual$water_depth_fraction,
                                       settings$water_properties)
      soil_node <- attr(table, "soil_node")
    }
    # the site: the soil, and the latitude (the breeding season of the energy budget), unless given
    site <- c(.soil_parameters_from_micro(micro, soil_node),
              if (length(micro$longlat) >= 2) list(latitude_deg = micro$longlat[[2]]))
    conditions <- .run_conditions(environment, site)
  } else {
    if (length(.pond(environment))) stop("run_model: a pond goes with a NicheMapR micro output; an environment table gives the water temperature where the animal is (temperature_water_C)", call. = FALSE)
    table <- environment$data
    conditions <- .run_conditions(environment)
  }
  output <- .run_ectophys(if (places) NULL else table, parameters, settings, conditions, climate, table$doy)
  # calendar columns of the input, matched by time (NA for a final row between input
  # times, e.g. the time of lethal dehydration)
  index <- match(output$time_s, table$time_s)
  for (name in intersect(c("date", "doy", "hour"), names(table))) {
    output[[name]] <- table[[name]][index]
  }
  if (places) {
    output$microhabitat <- ifelse(output$in_water == 1, "water",
                           ifelse(is.na(output$retreat_depth_cm), "surface",
                                  paste0("retreat_", ifelse(output$retreat_shaded == 1, "shade", "open"), "_",
                                         format(output$retreat_depth_cm, trim = TRUE, drop0trailing = TRUE), "cm")))
    output$active <- output$active == 1
    # the body state by its name (the column is its index from 0); in a life cycle whose
    # stages or periods have different body states, the index in the list of each
    animals <- if (cycle) c(parameters$stages, lapply(parameters$periods, `[[`, "parameters")) else list(parameters)
    state_names <- lapply(animals, .body_state_names)
    if (all(vapply(state_names, identical, logical(1), state_names[[1]]))) {
      output$body_state <- state_names[[1]][output$body_state + 1]
    }
  }
  info <- attr(output, "info")
  first <- intersect(c("date", "doy", "hour", "time_s"), names(output))
  output <- output[, c(first, setdiff(names(output), first))]
  attr(output, "info") <- info
  attr(output, "parameters") <- parameters
  attr(output, "settings") <- settings
  if (identical(unname(info["stopped_early"]), "true")) {
    hint <- if (identical(unname(info["stop_reason"]), "lethal dehydration")) "; use on_lethal_dehydration = \"rehydrate\" in the settings to continue" else ""
    message(sprintf("the run stopped at %s after %.1f h%s", info[["stop_reason"]],
                    as.numeric(info[["stop_time_s"]]) / 3600, hint))
  }
  output
}

# Many runs at once, each independent of the others, spread over `cores` processes. Each of
# the three arguments is one object or a list of them, recycled to the longest (as in
# mapply): for example one environment, a list of animals of several sizes and one
# settings. Returns a list of the outputs of run_model(), named as the longest list (or
# numbered); a run that fails gives its error (a condition) in its place, with a warning
# that names it. The processes are forked copies of this R session (parallel::mclapply);
# where that is not possible (Windows) or with cores = 1, the runs are made one after the
# other.
run_models <- function(environment, parameters, settings, cores = parallel::detectCores()) {
  as_list <- function(x, class_names) if (inherits(x, class_names)) list(x) else x
  environments <- as_list(environment, "ectophys_environment")
  animals <- as_list(parameters, c("ectophys_parameters", "ectophys_life_cycle"))
  runs <- as_list(settings, "ectophys_settings")
  lengths <- c(length(environments), length(animals), length(runs))
  if (any(lengths == 0)) stop("run_models: give at least one environment, animal and settings", call. = FALSE)
  n <- max(lengths)
  if (any(n %% lengths != 0)) stop("run_models: the lists must have lengths that divide the longest", call. = FALSE)
  pick <- function(x, i) x[[(i - 1) %% length(x) + 1]]
  one_run <- function(i) {
    tryCatch(run_model(pick(environments, i), pick(animals, i), pick(runs, i)), error = function(e) e)
  }
  cores <- max(1L, min(as.integer(cores), n))
  outputs <- if (cores > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(n), one_run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(n), one_run)
  }
  longest <- list(environments, animals, runs)[[which.max(lengths)]]
  names(outputs) <- if (is.null(names(longest))) seq_len(n) else names(longest)
  failed <- vapply(outputs, inherits, logical(1), what = "condition")
  if (any(failed)) {
    warning("run_models: ", sum(failed), " of ", n, " runs failed: ",
            paste(names(outputs)[failed], collapse = ", "), call. = FALSE)
  }
  outputs
}

# Runs the energy budget (the DEB model, src/deb/) alone from a series of body
# temperatures (C), in mode "given", with the DEB model of the settings (the standard one
# when they have deb = "none"). temperature_C[i] and foraging[i] (TRUE or FALSE: whether
# the animal forages) hold from time_s[i] to time_s[i + 1] (by default steps of step_s).
# Row i of the result is the state at time_s[i] and what happened over the interval that
# ended there. `environment`: the conditions, e.g. the food, model_environment(deb_f = 0.8).
run_deb <- function(temperature_C, parameters, settings, environment = model_environment(), foraging = TRUE,
                    step_s = 3600, time_s = NULL) {
  .check_run(environment, parameters, settings, "run_deb")
  if (!is.null(environment$data)) stop("run_deb: the environment holds only conditions: model_environment(deb_f = ...)", call. = FALSE)
  n <- length(temperature_C)
  if (is.null(time_s)) time_s <- (seq_len(n) - 1) * step_s
  foraging <- rep_len(foraging, n)
  if (!all(foraging %in% c(0, 1))) stop("run_deb: foraging must be TRUE or FALSE (1 or 0)", call. = FALSE)
  table <- data.frame(time_s = time_s, temperature_core_C = temperature_C, foraging = as.numeric(foraging))
  model <- if (identical(settings$deb, "none")) "std" else settings$deb
  .run_ectophys(table, parameters, model_settings(settings, mode = "given", deb = model), environment$conditions)
}

# The body geometry (areas, lengths, volume, internal conductances) for each standard mass
# (g; by default that of the parameters), e.g. body_geometry(model_parameters("lizard"),
# c(1, 10, 40)).
body_geometry <- function(parameters, standard_mass_g = NULL) {
  if (!inherits(parameters, "ectophys_parameters")) stop("body_geometry: parameters must come from model_parameters()", call. = FALSE)
  if (is.null(standard_mass_g)) standard_mass_g <- parameters$standard_mass_g
  values <- .full_values(parameters, model_settings())
  .result_frame(.ectophys$body_geometry_cpp(.parameter_text(values), as.numeric(standard_mass_g)), parameters,
                model_settings())
}

# The core temperature from Eq. 7 at steady state with the measured skin temperature
# (column temperature_skin_C) of every row of an environment table (Tracy's Table 3).
core_from_skin <- function(environment, parameters, settings) {
  .check_run(environment, parameters, settings, "core_from_skin")
  if (!is.data.frame(environment$data)) stop("core_from_skin: the environment must be a data frame with temperature_skin_C", call. = FALSE)
  values <- .full_values(parameters, settings, .run_conditions(environment))
  .result_frame(.ectophys$core_from_skin_cpp(.parameter_text(values), as.list(as.data.frame(environment$data))),
                parameters, settings)
}

# The names of the body states of an animal, in the order of the model (the index of the
# output column body_state, from 0): usual, those of body_states, and pressed unless
# body_states defines it (core/options.cpp).
.body_state_names <- function(values) {
  defined <- vapply(strsplit(trimws(values$body_states), "[[:space:]]+"), `[`, character(1), 1)
  c("usual", defined, if (!"pressed" %in% defined) "pressed")
}

# One body state of the parameter body_states, as its text:
#   body_state("water_conserving", exposed = 0.764, when = "dry")
# gives "water_conserving exposed=0.764 when=dry". The fields (core/options.h, BodyState):
# exposed, contact and silhouette are factors on the usual body (exposed not given: the
# skin not in contact; silhouette not given: as the visible area); solar_absorptivity,
# skin_resistance_s_m and skin_wet_fraction replace the parameter while the state is
# taken; when, any of "hot", "cold" and "dry", the unmet needs for which behaviour tries
# it (none: only as the usual state, body_state).
body_state <- function(name, exposed = NULL, contact = NULL, silhouette = NULL, solar_absorptivity = NULL,
                       skin_resistance_s_m = NULL, skin_wet_fraction = NULL, when = NULL) {
  if (!is.character(name) || length(name) != 1 || !grepl("^[A-Za-z][A-Za-z0-9_]*$", name)) {
    stop("body_state: the name must be a single word of letters, digits and _", call. = FALSE)
  }
  fields <- list(exposed = exposed, contact = contact, silhouette = silhouette, solar_absorptivity = solar_absorptivity,
                 skin_resistance_s_m = skin_resistance_s_m, skin_wet_fraction = skin_wet_fraction)
  fields <- fields[!vapply(fields, is.null, logical(1))]
  for (field in names(fields)) {
    value <- fields[[field]]
    if (!is.numeric(value) || length(value) != 1 || !is.finite(value)) stop("body_state: ", field, " must be a single number", call. = FALSE)
  }
  text <- paste(c(name, paste0(names(fields), "=", vapply(fields, format, character(1), digits = 15))), collapse = " ")
  if (!is.null(when)) {
    if (!is.character(when) || !length(when) || !all(when %in% c("hot", "cold", "dry"))) {
      stop("body_state: when must be any of \"hot\", \"cold\" and \"dry\"", call. = FALSE)
    }
    text <- paste0(text, " when=", paste(unique(when), collapse = "+"))
  }
  text
}

# One decision of behaviour, explained: at one hour (day of year `doy`, `hour` 0-23) of a
# micro environment, for an animal in the state `now`: list(temperature_core_C (needed),
# hydration = 1, microhabitat = "surface", shade_percent = 0 (at the surface),
# water_depth_fraction = 0 (in water), time_since_contact_s = 3600). Its usual place (the
# parameters microhabitat and shade_percent) is, as in run_model(), where it returns to.
# Returns a list of class ectophys_explanation, printed as a report:
#   steps    every step of the rules in words, in the order taken, with the numbers it
#            compared (the targets, the period of the hour, each check and its outcome,
#            including those that predict no option, and why the place was chosen);
#   options  a data frame of every option predicted, in order, with the step that
#            predicted it, its predicted temperature at the end of the hour (for the
#            threshold rules, its steady state), its steady state, hydration and
#            shortfalls; `chosen` marks the choice (none when it was not predicted);
#   place    the place chosen, in words.
explain_behaviour <- function(environment, parameters, settings, doy, hour, now) {
  .check_run(environment, parameters, settings, "explain_behaviour")
  if (!.is_micro(environment)) stop("explain_behaviour: the environment must come from a NicheMapR micro output", call. = FALSE)
  state <- utils::modifyList(list(hydration = 1, microhabitat = "surface", shade_percent = 0, water_depth_fraction = 0,
                                  time_since_contact_s = 3600), now)
  if (is.null(state$temperature_core_C)) stop("explain_behaviour: now must give temperature_core_C", call. = FALSE)
  micro <- environment$data
  met <- as.data.frame(micro$metout)
  row <- which(met$DOY == doy & met$TIME / 60 == hour)
  if (length(row) != 1) stop("explain_behaviour: no single hour of micro at that doy and hour", call. = FALSE)
  values <- .full_values(parameters, settings, .run_conditions(environment, .soil_parameters_from_micro(micro, 1)))
  mass_kg <- state$hydration * parameters$standard_mass_g / 1000
  climate <- .microclimate_from_micro(micro, .condition(environment, "solar_diffuse_fraction"), .pond(environment))
  result <- .ectophys$explain_behaviour_cpp(.parameter_text(values), climate, row - 1, state$temperature_core_C, mass_kg,
                                            state$microhabitat, state$shade_percent, state$water_depth_fraction,
                                            state$time_since_contact_s)
  options <- as.data.frame(result$options)
  if (identical(parameters$behaviour_active, "thresholds")) {  # no targets: no shortfalls
    options$temperature_shortfall_C <- NA_real_
    options$hydration_shortfall <- NA_real_
  }
  options$chosen <- if (is.na(result$chosen)) rep(FALSE, nrow(options)) else seq_len(nrow(options)) == result$chosen
  structure(list(steps = result$steps, options = options, place = result$place,
                 doy = doy, hour = hour, now = state),
            class = "ectophys_explanation")
}

print.ectophys_explanation <- function(x, ...) {
  cat("Behaviour at day ", x$doy, ", hour ", x$hour, "\n\n", sep = "")
  # each step wrapped to the width of the console, continuation lines indented
  for (step in x$steps) {
    indent <- nchar(step) - nchar(sub("^ +", "", step))
    cat(strwrap(trimws(step), width = getOption("width") - 1, indent = indent, exdent = indent + 3), sep = "\n")
  }
  cat("\n")
  if (nrow(x$options) > 0) {
    cat("Options predicted (", nrow(x$options), "):\n", sep = "")
    shown <- x$options[, vapply(x$options, function(column) !all(is.na(column)), logical(1)), drop = FALSE]
    numbers <- vapply(shown, is.double, logical(1))
    shown[numbers] <- lapply(shown[numbers], round, 3)
    print(shown, row.names = FALSE)
  } else {
    cat("No option was predicted (see the steps).\n")
  }
  cat("\nChosen: ", x$place, "\n", sep = "")
  invisible(x)
}

# The environment table where an animal is when it does not move (its usual place: the
# parameters microhabitat, shade_percent and water_depth_fraction), from a micro
# environment, with the soil hydraulic parameters of its soil as attribute
# "soil_parameters": what run_model() runs without behaviour with these settings (in water
# the substrate conductivity is that of the water by the setting water_properties). See
# .environment_from_micro().
environment_at <- function(environment, parameters, settings = model_settings()) {
  if (!inherits(environment, "ectophys_environment") || !.is_micro(environment)) {
    stop("environment_at: the environment must be model_environment() of a NicheMapR micro output", call. = FALSE)
  }
  if (!inherits(parameters, "ectophys_parameters")) stop("environment_at: parameters must come from model_parameters()", call. = FALSE)
  if (!inherits(settings, "ectophys_settings")) stop("environment_at: settings must come from model_settings()", call. = FALSE)
  .environment_from_micro(environment, parameters$shade_percent, parameters$microhabitat, parameters$water_depth_fraction,
                          settings$water_properties)
}

# ---- running (internal) ----

.check_run <- function(environment, parameters, settings, caller) {
  if (!inherits(environment, "ectophys_environment")) stop(caller, ": environment must come from model_environment()", call. = FALSE)
  if (!inherits(parameters, c("ectophys_parameters", "ectophys_life_cycle"))) {
    stop(caller, ": parameters must come from model_parameters()",
         if (caller == "run_model") " or model_life_cycle()", call. = FALSE)
  }
  if (!inherits(settings, "ectophys_settings")) stop(caller, ": settings must come from model_settings()", call. = FALSE)
}

# Every value as text, as the C++ code reads it (numbers with 15 digits, logicals as
# true/false, vectors joined by commas).
.parameter_text <- function(values) {
  vapply(names(values), function(name) {
    value <- values[[name]]
    if (is.logical(value)) value <- tolower(as.character(value))
    if (is.numeric(value)) value <- format(value, digits = 15, scientific = FALSE, trim = TRUE)
    paste(value, collapse = ",")
  }, character(1))
}

# The full list the C++ code reads: the parameters, the settings and the environment
# conditions (the defaults, then those of the micro output, then those given).
.full_values <- function(parameters, settings, conditions = list()) {
  environment <- model_defaults("environment")
  environment[names(conditions)] <- conditions
  c(.unclass_values(parameters), .unclass_values(settings), environment)
}

# A result of the C++ code (list(output, info)) as a data frame with attributes info,
# parameters and settings.
.result_frame <- function(result, parameters, settings) {
  output <- as.data.frame(result$output)
  attr(output, "info") <- result$info
  attr(output, "parameters") <- parameters
  attr(output, "settings") <- settings
  output
}

# The environment conditions of a run: those of the soil of the micro output (`soil`, a
# list from .soil_parameters_from_micro()), then those given; without those used to build
# the environment from a micro output (the pond, the soil node, the diffuse fraction).
.run_conditions <- function(environment, soil = NULL) {
  conditions <- soil
  conditions[names(environment$conditions)] <- environment$conditions
  conditions[c(.pond_names, "substrate_soil_node", "solar_diffuse_fraction")] <- NULL
  if (is.null(conditions)) list() else conditions
}

# The pond of an environment: its hourly conditions (from pond_from_soil()).
.pond_names <- c("temperature_water_surface_C", "temperature_water_bottom_C", "water_depth_cm",
                 "temperature_water_profile_C")
.pond <- function(environment) {
  pond <- environment$conditions[intersect(.pond_names, names(environment$conditions))]
  pond[lengths(pond) > 0]
}

# Runs the C++ code on an environment table (columns of src/io/environment.h; NULL with
# a microclimate) or on a microclimate from .microclimate_from_micro() (runs with
# behaviour), with the environment conditions as a named list, and returns the result as
# a data frame.
.run_ectophys <- function(table, parameters, settings, conditions = list(), microclimate = NULL, doy = table$doy) {
  conditions <- .check_values(conditions, "environment", "conditions")
  usual <- if (inherits(parameters, "ectophys_life_cycle")) parameters$stages[[1]] else parameters
  hourly <- .hourly_conditions(conditions, table, microclimate, usual$microhabitat)
  conditions <- hourly$conditions
  table <- hourly$table
  microclimate <- hourly$microclimate
  columns <- if (is.null(table)) NULL else as.list(as.data.frame(table))
  if (inherits(parameters, "ectophys_life_cycle")) {
    cycle <- .life_cycle_text(parameters, settings, conditions, doy)
    result <- .ectophys$model_run_cpp(cycle$stages[[1]], columns, microclimate, cycle)
    output <- .result_frame(result, parameters, settings)
    if (!is.null(output$life_stage)) output$life_stage <- .life_stages[output$life_stage]
    if (!is.null(output$period)) output$period <- c("", names(parameters$periods))[output$period + 1]
    return(output)
  }
  values <- .full_values(parameters, settings, conditions)
  .result_frame(.ectophys$model_run_cpp(.parameter_text(values), columns, microclimate), parameters, settings)
}

# The conditions given hourly (one value per hour or row) go with the hours of the
# environment, the others to the C++ code as conditions; returns list(conditions without
# them, table, microclimate):
#   the food density (deb_X, deb_X_surface, deb_X_retreat, deb_X_water): into the
#     microclimate per kind of place (that of the place, else the hourly deb_X when the
#     place has no condition of its own), or into the table as the column deb_X (that of
#     the usual place, `microhabitat`)
#   the water to drink (drinking_water_available): into the microclimate (at the surface)
#     or the table
.hourly_conditions <- function(conditions, table, microclimate, microhabitat) {
  hours <- if (!is.null(microclimate)) length(microclimate$solar_global_W_m2) else nrow(table)
  hourly_names <- c("deb_X", "deb_X_surface", "deb_X_retreat", "deb_X_water", "drinking_water_available")
  hourly <- names(conditions)[names(conditions) %in% hourly_names & lengths(conditions) > 1]
  for (name in hourly) {
    if (length(conditions[[name]]) != hours) stop(name, ": give one value, or one per hour of the environment (", hours, ")", call. = FALSE)
  }
  food <- setdiff(hourly, "drinking_water_available")
  of_place <- function(kind) {
    own <- paste0("deb_X_", kind)
    if (own %in% food) conditions[[own]] else if ("deb_X" %in% food && !own %in% names(conditions)) conditions$deb_X
  }
  if (!is.null(microclimate)) {
    for (kind in c("surface", "retreat", "water")) microclimate[[paste0("deb_X_", kind)]] <- of_place(kind)
    if ("drinking_water_available" %in% hourly) microclimate$drinking_water_available <- conditions$drinking_water_available
  } else if (length(hourly)) {
    kind <- if (microhabitat == "surface" || microhabitat == "water") microhabitat else "retreat"
    column <- of_place(kind)
    if (!is.null(column)) table$deb_X <- column
    if ("drinking_water_available" %in% hourly) table$drinking_water_available <- conditions$drinking_water_available
  }
  conditions[hourly] <- NULL
  list(conditions = conditions, table = table, microclimate = microclimate)
}

# ---------------------------------------------------------------------------
# Add-my-Pet and NicheMapR micro outputs
# ---------------------------------------------------------------------------

# An entry of the Add-my-Pet collection (allStat.Rda, from the Add-my-Pet website) as a
# named list with the collection's names (p.Am, E.Hb, L.i, ...). `species` as in the
# collection, with a space, a dot or an underscore ("Ichthyosaura alpestris"). The
# collection is read once per session from `file`. `species` can also be the results
# file of an entry or of an estimation of one's own (results_<species>.mat, from the
# entry's page or from DEBtool): its parameters (p.Am filled in by amp_parameters()).
amp_entry <- function(species, file = Sys.getenv("AMP_ALLSTAT", path.expand("~/Documents/DEB/allStat.Rda"))) {
  if (grepl("[.]mat$", species)) return(.amp_from_mat(species))
  if (is.null(.ectophys$allstat) || !identical(.ectophys$allstat_file, file)) {
    if (!file.exists(file)) stop("no Add-my-Pet collection at ", file, " (set AMP_ALLSTAT or give file)")
    collection <- new.env()
    load(file, envir = collection)
    .ectophys$allstat <- collection$allStat$allStat
    .ectophys$allstat_file <- file
  }
  names <- unlist(labels(.ectophys$allstat))
  index <- which(names == gsub("[ _]", ".", species))
  if (length(index) != 1) stop("no Add-my-Pet entry ", species)
  entry <- .ectophys$allstat[[index]]
  values <- lapply(seq_along(entry), function(i) {
    value <- unlist(entry[[i]])
    if (is.numeric(value)) as.numeric(value) else value
  })
  stats::setNames(values, dimnames(entry)[[1]])
}

# The parameters of a DEBtool estimation (a results_<species>.mat file, written by the
# Add-my-Pet estimation routines) as a named list like amp_entry(), with the model type
# as `model`. Read with R.matlab. Such files have no p.Am: it is z p_M / kappa
# (Add-my-Pet's covariation rules), filled in by amp_parameters().
.amp_from_mat <- function(file) {
  if (!requireNamespace("R.matlab", quietly = TRUE)) stop("reading ", file, " needs the R package R.matlab", call. = FALSE)
  if (!file.exists(file)) stop("no file ", file, call. = FALSE)
  # readMat warns that it cannot convert some strings to UTF-8; those strings are not used
  results <- withCallingHandlers(R.matlab::readMat(file), warning = function(w) {
    if (grepl("convertUTF8", paste(deparse(conditionCall(w)), collapse = ""))) invokeRestart("muffleWarning")
  })
  if (is.null(results$par)) stop(file, " has no par (not a DEBtool results file)", call. = FALSE)
  entry <- lapply(results$par[, 1, 1], function(value) as.numeric(unlist(value)))
  entry <- entry[lengths(entry) == 1]
  meta <- dimnames(results$metaPar)[[1]]
  if ("model" %in% meta) entry$model <- as.character(unlist(results$metaPar[which(meta == "model"), 1, 1]))
  entry
}

# The DEB parameters of an Add-my-Pet entry on an animal. `species` is a species name (read
# with amp_entry() from the collection in `file`), a DEBtool results_<species>.mat file
# (an estimation of one's own, read with R.matlab), or an entry as a named list (names
# such as "p.Am" or "p_Am"). `base` is as for model_parameters() (a preset name, a file
# or a model_parameters() object; nothing = the built-in defaults). Returns a
# model_parameters() object. The parameters of the model are named deb_ + their Add-my-Pet
# symbol, in its units, so they map one to one; p_Am is z p_M / kappa when the entry has
# no p_Am; the composition vectors are built from n_CX ... n_NP, and the decline outside
# T_L - T_H is switched off when the entry has no T_L or T_H. E_0 is left to be computed
# (it follows from the parameters), and the food level f of the entry's data is not
# taken (the food is a condition of the environment, deb_f).
# `sex = "male"` gives the male of an entry with a male zoom factor z_m (deb_z_m), as
# Add-my-Pet estimates males: the surface-
# specific rates times z_m / z ({p_Am}, so [E_m] = {p_Am} / v too, and the gut's {p_Xm}),
# the puberty threshold of the males E_Hpm when the entry has it, and the reproduction
# buffer released continuously (deb_reproduction = continuous), not as clutches. When
# and where he releases it (the breeding season) is set by spawning_places, in a period
# of model_life_cycle():
#   newt <- amp_parameters("Ichthyosaura alpestris", base = "newt")
#   male <- amp_parameters("results_Ichthyosaura_alpestris.mat", base = "newt", sex = "male")
amp_parameters <- function(species, base = NULL, sex = c("female", "male"),
                           file = Sys.getenv("AMP_ALLSTAT", path.expand("~/Documents/DEB/allStat.Rda"))) {
  sex <- match.arg(sex)
  from_mat <- is.character(species) && grepl("[.]mat$", species)
  amp <- if (is.character(species)) amp_entry(species, file) else species
  names(amp) <- gsub(".", "_", names(amp), fixed = TRUE)
  value <- function(name) as.numeric(unlist(amp[[name]]))
  # {p_Am} = z [p_M] / kappa (covariation rules), for entries without p_Am (DEBtool results)
  if (!"p_Am" %in% names(amp) && all(c("z", "p_M", "kap") %in% names(amp))) amp$p_Am <- value("z") * value("p_M") / value("kap")
  symbols <- c("p_Am", "v", "kap", "kap_R", "kap_X", "kap_P", "p_M", "p_T", "k_J", "E_G", "E_Hb", "E_Hj", "E_Hp",
               "h_a", "s_G", "del_M", "T_ref", "T_A", "T_L", "T_H", "T_AL", "T_AH", "d_V", "d_E", "d_X",
               "mu_X", "mu_E", "mu_V", "mu_P", "z_m")
  out <- list()
  for (symbol in intersect(symbols, names(amp))) out[[paste0("deb_", symbol)]] <- value(symbol)
  for (compound in c("X", "E", "V", "P", "N")) {
    indices <- paste0("n_", c("C", "H", "O", "N"), compound)
    if (all(indices %in% names(amp))) out[[paste0("deb_n_", compound)]] <- vapply(indices, value, numeric(1), USE.NAMES = FALSE)
  }
  if (!"T_L" %in% names(amp)) out$deb_T_AL <- 0
  if (!"T_H" %in% names(amp)) out$deb_T_AH <- 0
  if (!is.null(amp$model) && !identical(as.character(unlist(amp$model)), "std")) {
    warning("the Add-my-Pet entry is typified model ", unlist(amp$model), "; ectophys has the standard model (std)")
  }
  label <- if (from_mat) paste("DEBtool", basename(species)) else if (is.character(species)) paste("Add-my-Pet", species) else "Add-my-Pet"
  animal <- .build_values("parameters", base, list(out), label, .label(substitute(base)))
  if (sex == "female") return(animal)
  v <- .unclass_values(animal)
  if (!(v$deb_z_m > 0)) stop("amp_parameters: sex = \"male\" needs the zoom factor of the males, z_m, which ", label, " does not have", call. = FALSE)
  # z = kappa {p_Am} / [p_M]; a male has z_m instead: {p_Am}, {p_Xm} times z_m / z
  ratio <- v$deb_z_m / (v$deb_kap * v$deb_p_Am / v$deb_p_M)
  male <- list(deb_p_Am = v$deb_p_Am * ratio, deb_p_Xm = v$deb_p_Xm * ratio, deb_reproduction = "continuous")
  if ("E_Hpm" %in% names(amp)) male$deb_E_Hp <- value("E_Hpm")
  .build_values("parameters", animal, list(male), paste(label, "male"), label)
}

# A pond approximated from the soil of a NicheMapR micro output, without a pond model, as
# the conditions of model_environment(): the water temperature at the surface and at the
# bottom are those of the soil at surface_cm and depth_cm (nodes of micro$DEP), under open
# or shaded ground, and not below ice_C (water under ice); the depth of the pond is depth_cm,
# or with depth_from_pool = TRUE that of the water pooled on the surface (metout POOLDEP,
# mm, up to depth_cm; 0 = dry), with the bottom at the deepest node within the water each
# hour:
#   model_environment(micro, pond_from_soil(micro, depth_cm = 30))
# Soil conducts heat but does not mix as water does, so this is a proxy: measured water
# temperatures (loggers) or a pond model replace it, given as the same conditions
# (temperature_water_surface_C, temperature_water_bottom_C, water_depth_cm, one per hour).
# After Enriquez-Urzelai et al. (2019, Global Change Biology 25: 2633-2647), who took the
# water of a 30 cm pond as the saturated soil two nodes above the pond depth, with water
# pooled by a clay soil (90% clay), rainmult = 2.8 and rainfrac = 0.1 in NicheMapR's
# microclimate model.
pond_from_soil <- function(micro, depth_cm = 30, surface_cm = 2.5, ground = c("shaded", "open"),
                           depth_from_pool = FALSE, ice_C = 0) {
  ground <- match.arg(ground)
  soil <- micro[[if (ground == "shaded") "shadsoil" else "soil"]]
  if (is.null(soil)) stop("pond_from_soil: micro has no soil temperatures under ", ground, " ground (runshade = 1 for shaded)", call. = FALSE)
  depths <- micro$DEP
  node_of <- function(cm) {
    node <- which(abs(depths - cm) < 1e-9)
    if (length(node) != 1) stop("pond_from_soil: no soil node at ", cm, " cm (micro$DEP: ", paste(depths, collapse = ", "), ")", call. = FALSE)
    node
  }
  temperatures <- unname(as.matrix(soil)[, -(1:2), drop = FALSE])  # hour x node
  surface_node <- node_of(surface_cm)
  bottom_node <- rep(node_of(depth_cm), nrow(temperatures))
  pond <- list()
  if (depth_from_pool) {
    pool_cm <- pmin(as.data.frame(micro$metout)$POOLDEP / 10, depth_cm)
    # the deepest node within the water, and at least the surface node
    bottom_node <- vapply(pool_cm, function(d) max(surface_node, which(depths <= d + 1e-9)), numeric(1))
    pond$water_depth_cm <- pool_cm
  } else {
    pond$water_depth_cm <- rep(depth_cm, nrow(temperatures))
  }
  pond$temperature_water_surface_C <- pmax(temperatures[, surface_node], ice_C)
  pond$temperature_water_bottom_C <- pmax(temperatures[cbind(seq_len(nrow(temperatures)), bottom_node)], ice_C)
  pond[c("temperature_water_surface_C", "temperature_water_bottom_C", "water_depth_cm")]
}

# ---- the micro output as the C++ code reads it (internal) ----

# The environment table of one place from a micro environment (the environment is built by
# the C++ code, src/microhabitats/), with the conditions substrate_soil_node,
# solar_diffuse_fraction, water_profile and the pond of the environment:
#   microhabitat: "surface", "water" (the pond, at depth fraction water_depth_fraction, 0
#     surface to 1 bottom, with the profile water_profile; the water is the substrate, with
#     the conductivity of the setting water_properties), or a retreat (burrow) at a soil
#     node, "retreat_open_<d>cm" under open ground or "retreat_shade_<d>cm" under shaded
#     ground, for a depth d of micro$DEP (0, 2.5, 5, 10, 15, 20, 30, 50, 100, 200 cm for
#     micro_global). In a retreat the air and the substrate are at the soil temperature of
#     the node, the humidity is that of the soil air, the air is still, and the thermal
#     radiation is that of the surrounding soil (no sun).
#   shade: percent, between micro's minimum and maximum shade (surface only). Air
#     temperature, humidity, wind, sky temperature, soil surface temperature, soil water
#     potential and soil thermal conductivity are interpolated between the minimum-shade
#     (metout, soil, ...) and maximum-shade (shadmet, shadsoil, ...) outputs, as NicheMapR's
#     ectotherm model does; solar radiation is reduced by the shade.
# Global radiation is split into the direct beam on a surface normal to the sun,
# S = SOLR (1 - d) / cos(z) (limited to 1367 W/m2), and scattered skylight, s = SOLR d.
# Attributes: "soil_node" (1 = surface) and "soil_parameters", the soil hydraulic
# parameters of the node in contact with the animal.
.environment_from_micro <- function(environment, shade, microhabitat, water_depth_fraction, water_properties) {
  micro <- environment$data
  climate <- .microclimate_from_micro(micro, .condition(environment, "solar_diffuse_fraction"), .pond(environment))
  result <- .ectophys$microhabitat_environment_cpp(climate, microhabitat, shade,
                                                   .condition(environment, "substrate_soil_node") - 1,
                                                   water_depth_fraction, .condition(environment, "water_profile"),
                                                   water_properties)
  met <- as.data.frame(micro$metout)
  table <- data.frame(doy = met$DOY, hour = met$TIME / 60, result$columns)
  if (inherits(micro$dates, "POSIXt") && length(micro$dates) == nrow(table)) {
    table <- cbind(date = micro$dates, table)
  }
  attr(table, "soil_node") <- result$soil_node + 1
  attr(table, "soil_parameters") <- .soil_parameters_from_micro(micro, result$soil_node + 1)
  table
}

# The Campbell soil hydraulic parameters of a soil node (1 = surface) of a micro output,
# as environment conditions (NULL if the micro run has none).
.soil_parameters_from_micro <- function(micro, node) {
  if (is.null(micro$KS)) return(NULL)
  list(soil_air_entry_J_kg = -abs(micro$PE[node]),
       soil_campbell_b = micro$BB[node],
       soil_saturated_conductivity_kg_s_m3 = micro$KS[node],
       soil_bulk_density_Mg_m3 = micro$BD[node],
       soil_mineral_density_Mg_m3 = micro$DD[node])
}

# The rain of every hour (mm) from NicheMapR's RAINFALL: hourly as given, or daily (one
# value per day, micro_global) spread evenly over the 24 hours of the day; none otherwise.
.hourly_rainfall <- function(rainfall, hours, day) {
  if (length(rainfall) == hours) return(as.numeric(rainfall))
  if (length(rainfall) == max(day)) return(as.numeric(rainfall)[day] / 24)
  numeric(0)
}

# The microclimate of a NicheMapR micro_* output as the C++ code reads it (the names of
# src/microhabitats/microhabitats.h; soil profiles as hour x node matrices), with the pond
# of the environment (`pond`, hourly conditions from pond_from_soil()).
.microclimate_from_micro <- function(micro, diffuse_fraction = 0.15, pond = list()) {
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
    list(temperature_air_C = table$TALOC, humidity_air_percent = table$RHLOC,
         wind_speed_m_s = table$VLOC, temperature_sky_C = table$TSKYC)
  }
  side <- function(prefix, met_table, soil, humid, pot, tcond) {
    values <- c(weather(met_table),
                list(soil_temperature_C = nodes(soil),
                     soil_air_humidity_percent = nodes(humid, 100),  # fraction in NicheMapR
                     soil_water_potential_J_kg = nodes(pot),
                     soil_thermal_conductivity_W_m_K = nodes(tcond)))
    values <- values[!vapply(values, is.null, logical(1))]
    stats::setNames(values, paste0(prefix, names(values)))
  }
  hourly_pond <- function(name) {
    values <- pond[[name]]
    if (is.null(values)) return(numeric(0))
    if (length(values) != hours) stop(name, ": give one value per hour of the microclimate (", hours, ")", call. = FALSE)
    values
  }
  c(list(shade_min_percent = per_hour(micro$minshade, 0),
         shade_max_percent = per_hour(micro$maxshade, 0),
         solar_global_W_m2 = met$SOLR, zenith_deg = met$ZEN,
         elevation_m = if (is.null(micro$elev)) 0 else micro$elev,
         ground_reflectivity = if (is.null(micro$REFL)) 0.2 else micro$REFL,
         diffuse_fraction = diffuse_fraction,
         depths_cm = if (is.null(micro$DEP)) numeric(0) else micro$DEP,
         # the pond, hourly, for the microhabitat "water": the water temperature at the
         # surface and at the bottom (C) and the depth (cm; 0 = dry)
         temperature_water_surface_C = hourly_pond("temperature_water_surface_C"),
         temperature_water_bottom_C = hourly_pond("temperature_water_bottom_C"),
         water_depth_cm = hourly_pond("water_depth_cm"),
         # optionally, the temperature at evenly spaced depth fractions (an hour x point
         # matrix, from a run of aquaclim, run_aqua())
         temperature_water_profile_C = if (is.null(pond$temperature_water_profile_C)) NULL else {
           profile <- as.matrix(pond$temperature_water_profile_C)
           if (nrow(profile) != hours) stop("temperature_water_profile_C: give one row per hour of the microclimate (", hours, ")", call. = FALSE)
           profile
         },
         # for drinking: the rain of every hour (mm; micro$RAINFALL hourly, or daily spread
         # evenly over the hours of the day, as micro_global gives it) and the dew fall
         # (mm/h, metout DEW)
         rainfall_mm = .hourly_rainfall(micro$RAINFALL, hours, day),
         dew_mm_h = if (is.null(met$DEW)) numeric(0) else met$DEW,
         day_of_year = if (is.null(met$DOY)) numeric(0) else met$DOY),
    side("open_", micro$metout, "soil", "humid", "soilpot", "tcond"),
    side("shaded_", micro$shadmet, "shadsoil", "shadhumid", "shadpot", "shadtcond"))
}

# Tracy's units -> SI
cal_cm2_min_to_W_m2 <- function(x) x * 4.184 / (1e-4 * 60)
cm_s_to_m_s <- function(x) x / 100
millibar_to_J_kg <- function(x) x * 0.1
g_cm_min_mb_to_kg_s_m3 <- function(x) x * 1e-3 / (1e-2 * 60 * 0.1)
cm2_min_to_m2_s <- function(x) x * 1e-4 / 60
blackbody_W_m2 <- function(temperature_C) 5.670367e-8 * (temperature_C + 273.15)^4

# Relative humidity (%) from dry- and wet-bulb temperatures (the psychrometer equation of
# the routine WETAIR of Tracy et al. 2016, Properties of air).
relative_humidity_from_wet_bulb <- function(dry_bulb_C, wet_bulb_C, pressure_Pa = 101325) {
  saturation <- function(t) {   # Goff-Gratch, t > 0 C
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
load_ectophys()
