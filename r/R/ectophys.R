#' ectophys: the water and energy model of Tracy (1976) for ectotherms
#'
#' The R interface to the ectophys model. A run is run_model(environment, parameters,
#' settings), three objects built by their constructors, model_environment(),
#' model_parameters() (or model_life_cycle()) and model_settings(), each from what it starts
#' from and the changes to it. Any value not given takes its built-in default (for the
#' animal, Tracy's 1976 leopard frog); model_values() lists every value. The model (the C
#' library src/apps/ectophys.cpp, with its R interface src/apps/r_glue.c) is compiled the
#' first time it is loaded, and again only after its C++ code changes; results come back to
#' R in memory. Names that start with a dot are internal.
#'
#' Load it from its folder, in development mode, devtools::load_all("ectophys/r"), which
#' reads the files as they are every time; or source("ectophys/r/R/ectophys.R"), without the
#' help pages.
#' @examples
#' \dontrun{
#' library(NicheMapR)
#' devtools::load_all("~/Documents/GitHub/ectophys/r")
#' micro <- micro_global(loc = c(-89.40, 43.07), timeinterval = 365, runmoist = 1, runshade = 1)
#' site <- model_environment(micro)                                  # the environment
#' newt <- model_parameters("newt", standard_mass_g = 8)             # the animal
#' run <- model_settings(mode = "steady_state", regulation = "temperature")  # the run
#' out <- run_model(site, newt, run)
#' plot(out$temperature_core_C, type = "l")
#' model_values()       # every value: kind, type, group, default, description
#' }
#' @keywords internal
"_PACKAGE"

.ectophys <- new.env()

# The ectophys folder, when this file is sourced: found from the location of this file
# (r/R/ectophys.R in the model folder). Loaded as a package, .onLoad sets it.
.ectophys$dir <- local({
  found <- NULL
  for (i in rev(seq_len(sys.nframe()))) {
    file <- sys.frame(i)$ofile
    if (!is.null(file) && basename(file) == "ectophys.R") {
      found <- dirname(dirname(dirname(normalizePath(file))))
      break
    }
  }
  if (is.null(found)) {
    candidates <- c(".", "ectophys", "..")
    hit <- candidates[file.exists(file.path(candidates, "r", "R", "ectophys.R"))]
    found <- if (length(hit)) normalizePath(hit[1]) else getwd()
  }
  found
})

#' The ectophys folder
#'
#' The folder of the model this session uses (the one with src/ and presets/). With `dir`,
#' switches to another copy of the model: sets the folder, resets the cached tables, and
#' compiles (when needed) and loads that copy.
#' @param dir the folder of another copy of ectophys; NULL: keep the current one.
#' @return the folder.
#' @export
ectophys_dir <- function(dir = NULL) {
  if (!is.null(dir)) {
    .ectophys$dir <- normalizePath(dir)
    .ectophys$table <- NULL
    .ectophys$defaults <- list()
    load_ectophys()
  }
  .ectophys$dir
}

#' Compile and load the model
#'
#' Compiles (only when the sources changed) and loads the model into R: the C library
#' (src/apps/ectophys.cpp, the whole model) and its R interface (src/apps/r_glue.c), compiled
#' by R CMD SHLIB into one shared object in .r_cache/, named by the sources it was made from.
#' Called when the package is loaded from the ectophys folder (or this file sourced). An
#' installed package (built by ./build.sh rpackage) has its model compiled when it was
#' installed, and nothing to compile.
#' @param force TRUE: compile even when no source changed.
#' @return TRUE, invisibly.
#' @export
load_ectophys <- function(force = FALSE) {
  if (isTRUE(.ectophys$installed)) {
    message("ectophys: this package was installed with its model compiled; to change the model, ",
            "build and install the package again (./build.sh rpackage)")
    return(invisible(TRUE))
  }
  source_dir <- file.path(.ectophys$dir, "src")
  # every module under src/ except the command-line program
  sources <- list.files(source_dir, pattern = "\\.(c|cpp|h)$", full.names = TRUE, recursive = TRUE)
  sources <- sources[sub(".*/src/", "", sources) != "apps/main.cpp"]
  hash_file <- tempfile()
  writeLines(paste(sub(".*/src/", "", sources), tools::md5sum(sources), collapse = ";"), hash_file)
  key <- substr(unname(tools::md5sum(hash_file)), 1, 16)
  unlink(hash_file)
  cache_dir <- file.path(.ectophys$dir, ".r_cache")
  dir.create(cache_dir, showWarnings = FALSE)
  library_path <- file.path(cache_dir, paste0("ectophys_", key, .Platform$dynlib.ext))
  if (force || !file.exists(library_path)) {
    message("compiling ectophys for R (only after the C++ code changes) ...")
    unlink(list.files(cache_dir, full.names = TRUE))
    unlink(.object_files(source_dir))
    building <- paste0(library_path, ".part")  # renamed when complete: another R never loads half a build
    log <- system2(file.path(R.home("bin"), "R"),
                   c("CMD", "SHLIB", "-o", shQuote(building), shQuote(file.path(source_dir, "apps", "r_glue.c")),
                     shQuote(file.path(source_dir, "apps", "ectophys.cpp"))), stdout = TRUE, stderr = TRUE)
    unlink(.object_files(source_dir))  # objects left in src/ by the build
    if (!file.exists(building)) stop("compiling ectophys failed:\n", paste(log, collapse = "\n"), call. = FALSE)
    file.rename(building, library_path)
  }
  if (!is.null(.ectophys$library)) try(dyn.unload(.ectophys$library[["path"]]), silent = TRUE)
  .bind_model(dyn.load(library_path))
}

# The R functions in .ectophys that call the entry points of src/apps/r_glue.c in a loaded
# shared object (`library`, from dyn.load() or library.dynam()).
.bind_model <- function(library) {
  .ectophys$library <- library
  entry <- function(name) getNativeSymbolInfo(paste0("r_ectophys_", name), .ectophys$library)
  model_run <- entry("model_run")
  model_runs <- entry("model_runs")
  value_file <- entry("value_file")
  body_geometry <- entry("body_geometry")
  core_from_skin <- entry("core_from_skin")
  place_environment <- entry("place_environment")
  explain_behaviour <- entry("explain_behaviour")
  parameter_table <- entry("parameter_table")
  # the entry points of src/apps/r_glue.c
  .ectophys$model_run_cpp <- function(run) .Call(model_run, run)
  .ectophys$model_runs_cpp <- function(runs, threads) .Call(model_runs, runs, as.integer(threads))
  .ectophys$value_file_cpp <- function(path) .Call(value_file, path)
  .ectophys$body_geometry_cpp <- function(parameters, standard_masses_g) {
    .Call(body_geometry, parameters, standard_masses_g)
  }
  .ectophys$core_from_skin_cpp <- function(parameters, environment) .Call(core_from_skin, parameters, environment)
  .ectophys$place_environment_cpp <- function(parameters, microclimate) .Call(place_environment, parameters, microclimate)
  .ectophys$explain_behaviour_cpp <- function(parameters, microclimate, now) .Call(explain_behaviour, parameters, microclimate, now)
  .ectophys$model_parameter_table_cpp <- function() .Call(parameter_table)
  .ectophys$table <- NULL
  .ectophys$defaults <- list()
  invisible(TRUE)
}

.object_files <- function(source_dir) list.files(source_dir, pattern = "\\.o$", full.names = TRUE, recursive = TRUE)

#' The command-line program
#'
#' The path of the command-line program (bin/ectophys), for use outside R.
#' @return the path.
#' @export
ectophys_executable <- function() file.path(ectophys_dir(), "bin", "ectophys")
#' Build the command-line program
#'
#' Builds bin/ectophys with build.sh (when a source is newer than the program).
#' @return the path of the program, invisibly.
#' @export
build_ectophys <- function() {
  status <- system2("sh", shQuote(file.path(ectophys_dir(), "build.sh")), stdout = TRUE, stderr = TRUE)
  if (!file.exists(ectophys_executable())) stop("build failed:\n", paste(status, collapse = "\n"))
  invisible(ectophys_executable())
}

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

#' Every value of the model
#'
#' Table of every value of the model: name, kind (parameters, settings or environment),
#' type (number, numbers, flag, text or texts, a list of names), group, default (as text)
#' and description; of one kind only if `kind` is given.
#' @param kind "parameters", "settings" or "environment"; NULL: all.
#' @return a data frame, one row per value.
#' @export
model_values <- function(kind = NULL) {
  if (is.null(.ectophys$table)) .ectophys$table <- .ectophys$model_parameter_table_cpp()
  table <- .ectophys$table
  if (is.null(kind)) table else table[table$kind == match.arg(kind, c("parameters", "settings", "environment")), ]
}

#' The built-in defaults
#'
#' Named list of the built-in defaults (of one kind if `kind` is given).
#' @param kind "parameters", "settings" or "environment"; NULL: all.
#' @return a named list, each value as R reads it.
#' @export
model_defaults <- function(kind = NULL) {
  key <- if (is.null(kind)) "all" else kind
  if (is.null(.ectophys$defaults[[key]])) {
    table <- model_values(kind)
    .ectophys$defaults[[key]] <- stats::setNames(Map(.parse_value, table$default, table$type), table$name)
  }
  .ectophys$defaults[[key]]
}

#' The presets of the animal
#'
#' The presets of the animal: files presets/<name>.txt of the model folder.
#' @return their names ("frog", "lizard", "newt", ...).
#' @export
model_presets <- function() {
  sub("\\.txt$", "", list.files(file.path(.ectophys$dir, "presets"), pattern = "\\.txt$"))
}

#' The parameters of the animal
#'
#' The first argument is what to start from: a preset name (model_presets(): "frog",
#' "newt", "lizard"), a file of "key = value" lines (the format of the presets and of the
#' command-line program) or another model_parameters() object; nothing = the built-in
#' defaults (Tracy's 1976 leopard frog). The other arguments are the changes, name = value
#' or lists of them, from left to right. Each name must be a parameter of the animal
#' (model_values("parameters")).
#' @param ... what to start from, then the changes.
#' @return an object of class ectophys_parameters: a named list of every parameter, with
#'   the attribute "source", where each value came from.
#' @examples
#' \dontrun{
#' newt <- model_parameters("newt", standard_mass_g = 8)
#' small_newt <- model_parameters(newt, standard_mass_g = 2)
#' }
#' @export
model_parameters <- function(...) {
  .construct("parameters", list(...), .labels(substitute(list(...))))
}

#' The settings of the run
#'
#' The first argument is what to start from, another model_settings() object or a file of
#' "key = value" lines; nothing = the built-in defaults. The other arguments are the changes
#' (model_values("settings")): the mode, the processes and how they are computed, the
#' starting state, the solver, what to do at events.
#' @param ... what to start from, then the changes.
#' @return an object of class ectophys_settings.
#' @examples
#' \dontrun{
#' model_settings(mode = "steady_state", deb = "std", regulation = c("temperature", "water"))
#' }
#' @export
model_settings <- function(...) {
  .construct("settings", list(...), .labels(substitute(list(...))))
}

#' The environment of the run
#'
#' The first argument is what to start from: a microclimate (a NicheMapR micro output, or a
#' folder written by write_model_input()), with which the animal has its places, behaviour and
#' pond (the habitat route); an environment data frame (the columns of
#' src/environment/conditions.h), one place (the table route); or another model_environment()
#' object; nothing = only the conditions, for run_deb(). The other arguments are the
#' conditions it does not give (model_values("environment")), name = value or lists of them;
#' each one value or, where it changes in time, one per hour (food deb_X..., water to drink
#' drinking_water_available, the pond: a run of aquaclim, run_aqua(), whose water and ice are
#' taken from it, or measured water temperatures as temperature_water_profile_C,
#' water_depth_cm and water_ice_m). The soil's hydraulic parameters of a micro output are
#' taken from it at every depth (the place's depth applies), unless given (then at every
#' depth).
#' @param ... what to start from, then the conditions.
#' @return an object of class ectophys_environment: list(data, conditions).
#' @examples
#' \dontrun{
#' site <- model_environment(micro, run_aqua(aqua_weather(micro), aqua_parameters(), aqua_settings()),
#'                           deb_X_water = 20)
#' }
#' @export
model_environment <- function(...) {
  arguments <- list(...)
  labels <- .labels(substitute(list(...)))
  # a run of aquaclim (run_aqua(), a data frame of its hourly output) after the start is the pond
  for (k in seq_along(arguments)[-1]) if (.is_aqua_run(arguments[[k]])) arguments[[k]] <- .pond_from_aqua(arguments[[k]])
  named <- if (is.null(names(arguments))) rep(FALSE, length(arguments)) else names(arguments) != ""
  first <- if (length(arguments) && !named[1]) arguments[[1]] else NULL
  base <- NULL
  folder <- is.character(first) && length(first) == 1 && dir.exists(first)
  if (folder && !file.exists(file.path(first, "climate.csv"))) stop("model_environment: ", first, " is not a microclimate folder (no climate.csv)", call. = FALSE)
  if (inherits(first, "ectophys_environment") || is.data.frame(first) || (is.list(first) && !is.null(first$metout)) || folder) {
    base <- first
    arguments <- arguments[-1]
    labels <- labels[-1]
  }
  if (inherits(base, "ectophys_environment")) {
    data <- base$data
    start <- base$conditions
  } else if (folder) {  # a microclimate folder: its path, and the conditions of its environment.txt
    data <- structure(normalizePath(first), class = "ectophys_microclimate_folder")
    conditions_file <- file.path(first, "environment.txt")
    start <- if (file.exists(conditions_file)) .read_value_file(conditions_file) else list()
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

# The pond of a run of aquaclim as conditions: the depth (cm), the temperature at every
# fraction of the depth (an hour x points matrix) and the ice (m).
.pond_from_aqua <- function(run) {
  profile <- as.matrix(run[grep("^temperature_[0-9]+_C$", names(run))])
  dimnames(profile) <- NULL
  list(water_depth_cm = run$depth_m * 100, temperature_water_profile_C = profile, water_ice_m = run$ice_m)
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
# value of its `type` (column type of model_values(); the library has checked the name).
.parse_value <- function(text, type) {
  text <- trimws(text)
  parts <- if (text == "") character(0) else trimws(strsplit(text, ",", fixed = TRUE)[[1]])
  parts <- parts[parts != ""]
  switch(type,
         flag = if (text %in% c("true", "TRUE", "1", "yes")) TRUE else if (text %in% c("false", "FALSE", "0", "no")) FALSE else NA,
         number = , numbers = suppressWarnings(as.numeric(parts)),
         texts = parts,
         text)
}

# A file of "key = value" lines ("#" starts a comment) as a named list, read by the library
# (the same reader as the command line's); `lines`: those already read.
.read_value_file <- function(path, lines = .ectophys$value_file_cpp(path)) {
  if (any(lines$section != "")) stop(path, ": sections ([...]) belong in a life cycle file (model_life_cycle())", call. = FALSE)
  table <- model_values()
  types <- table$type[match(lines$key, table$name)]
  stats::setNames(lapply(seq_along(lines$key), function(i) .parse_value(lines$value[i], types[i])), lines$key)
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

.is_micro <- function(environment) is.list(environment$data) && !is.data.frame(environment$data)
# a microclimate folder (written by write_model_input()), by its path
.is_folder <- function(environment) inherits(environment$data, "ectophys_microclimate_folder")
.has_microclimate <- function(environment) .is_micro(environment) || .is_folder(environment)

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
#' @export
#' @noRd
print.ectophys_parameters <- function(x, ...) .print_values(x, "ectophys parameters (the animal)")
#' @export
#' @noRd
print.ectophys_settings <- function(x, ...) .print_values(x, "ectophys settings (the run)")
#' @export
#' @noRd
print.ectophys_environment <- function(x, ...) {
  cat("ectophys environment:", if (is.null(x$data)) "conditions only" else if (.is_micro(x)) "a NicheMapR micro output" else
      if (.is_folder(x)) paste("the microclimate folder", x$data) else sprintf("a data frame of %d rows", nrow(x$data)), "\n")
  for (name in names(x$conditions)) {
    cat(sprintf("  %-38s %s\n", name, .value_text(x$conditions[[name]])))
  }
  invisible(x)
}

# ---------------------------------------------------------------------------
# life cycles: stages and periods
# ---------------------------------------------------------------------------

.life_stages <- c("embryo", "larva", "juvenile", "adult")

#' A life cycle
#'
#' The animal (model_parameters()) and how it differs at each stage of its life, which the
#' energy budget sets from its maturity (deb = "std" or "romoli" in the settings): embryo
#' (E_H < E_Hb), larva (E_Hb <= E_H < E_Hj, with deb_E_Hj > 0), juvenile (up to E_Hp) and
#' adult. Every hour the animal is the first period that holds, otherwise its stage. All
#' share the settings, the environment and the parameters of the energy budget (deb_*).
#' @param animal the animal, model_parameters().
#' @param embryo,larva,juvenile,adult the changes to the animal at each stage, a list (NULL:
#'   the animal as it is).
#' @param periods a named list of model_period(), times of the year (or any hours) in which
#'   the animal has other values, e.g. adults in the pond in the breeding season.
#' @return an object of class ectophys_life_cycle, to give run_model() as its parameters.
#' @examples
#' \dontrun{
#' model_life_cycle(frog, larva = list(microhabitat = "water"),
#'                  periods = list(breeding = model_period(list(microhabitat = "water"),
#'                                                         stages = "adult", days = 60:120)))
#' }
#' @export
model_life_cycle <- function(animal, embryo = NULL, larva = NULL, juvenile = NULL, adult = NULL, periods = list()) {
  if (is.character(animal) && length(animal) == 1 && file.exists(animal)) return(.life_cycle_from_file(animal))
  if (!inherits(animal, "ectophys_parameters")) stop("model_life_cycle: the first argument is the animal, from model_parameters(), or a life cycle file", call. = FALSE)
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

# A life cycle file (the command line's: the animal, then [stage ...] and [period ...]
# sections), read by the library.
.life_cycle_from_file <- function(path) {
  lines <- .ectophys$value_file_cpp(path)
  base <- lines$section == ""
  values <- function(rows) .read_value_file(path, list(section = rep("", sum(rows)), key = lines$key[rows], value = lines$value[rows]))
  animal <- model_parameters(values(base))
  stages <- list()
  periods <- list()
  for (section in unique(lines$section[!base])) {
    rows <- lines$section == section
    words <- strsplit(section, " +")[[1]]
    if (words[1] == "stage") {
      stages[[words[2]]] <- values(rows)
      next
    }
    # when the period holds (selection): the model reads the days and hours of the day ("80-150, 200")
    own <- rows & lines$selection == "true"
    get <- function(key) if (any(own & lines$key == key)) lines$value[own & lines$key == key]
    hours <- if (!is.null(get("hours"))) utils::read.csv(file.path(dirname(path), get("hours")))[[1]] != 0
    periods[[words[2]]] <- model_period(values(rows & !own),
                                        stages = if (!is.null(get("stages"))) trimws(strsplit(get("stages"), ",")[[1]]),
                                        days = get("days"), hours_of_day = get("hours_of_day"), hours = hours)
  }
  do.call(model_life_cycle, c(list(animal), stages, list(periods = periods)))
}

#' A period of a life cycle
#'
#' The changes to the animal in some hours, for model_life_cycle().
#' @param changes the changes to the animal, a list.
#' @param stages the stages it applies to (NULL = all; needs deb).
#' @param days the days of the year of the period: numbers, or text as in a life cycle
#'   file ("80-150, 200").
#' @param hours_of_day the hours of the day (0-23) of the period, the same way.
#' @param hours TRUE or FALSE for every hour of the environment (any schedule).
#'   Every one given must hold; the days and hours of the day are those of the environment
#'   (its day_of_year and hour).
#' @return an object of class ectophys_period.
#' @export
model_period <- function(changes, stages = NULL, days = NULL, hours_of_day = NULL, hours = NULL) {
  if (!is.list(changes) || inherits(changes, c(.classes, "ectophys_life_cycle"))) {
    stop("model_period: the first argument is a list of the changes to the animal, e.g. list(microhabitat = \"water\")", call. = FALSE)
  }
  if (is.null(days) && is.null(hours_of_day) && is.null(hours)) stop("model_period: give its days of the year (days), its hours of the day (hours_of_day) or its hours", call. = FALSE)
  if (!is.null(stages) && !all(stages %in% .life_stages)) stop("model_period: stages must be among ", paste(.life_stages, collapse = ", "), call. = FALSE)
  if (!is.null(hours) && (!is.logical(hours) || anyNA(hours))) stop("model_period: hours must be TRUE or FALSE for every hour", call. = FALSE)
  structure(list(changes = changes, stages = stages, days = days, hours_of_day = hours_of_day, hours = hours),
            class = "ectophys_period")
}

#' @export
#' @noRd
print.ectophys_life_cycle <- function(x, ...) {
  cat("ectophys life cycle\n")
  cat("  stages with changes to the animal:", if (length(x$given)) paste(x$given, collapse = ", ") else "none", "\n")
  for (name in names(x$periods)) {
    period <- x$periods[[name]]
    cat(sprintf("  period %s: %s%s\n", name,
                if (!is.null(period$days)) paste0("days ", .ranges_text(period$days)) else "given hours",
                if (!is.null(period$stages)) paste0(", stages ", paste(period$stages, collapse = ", ")) else ""))
  }
  invisible(x)
}

# days or hours of the day as the model reads them: text ("80-150, 200", as in a life cycle
# file), or numbers as a list of them
.ranges_text <- function(x) if (is.null(x)) NULL else if (is.character(x)) x else paste(format(x, scientific = FALSE, trim = TRUE), collapse = ",")

# The life cycle as the library reads it (src/apps/r_glue.c, give_life_cycle): the values of
# every stage and period as text, and when each period holds.
.life_cycle_text <- function(cycle, settings, conditions) {
  number <- function(x) if (is.null(x)) NULL else as.numeric(x)
  periods <- lapply(names(cycle$periods), function(name) {
    period <- cycle$periods[[name]]
    list(name = name, parameters = .parameter_text(.given_values(period$parameters, settings, conditions)),
         days = .ranges_text(period$days), hours_of_day = .ranges_text(period$hours_of_day),
         hours = number(period$hours),
         stages = if (is.null(period$stages)) character(0) else period$stages)
  })
  list(stages = lapply(cycle$stages, function(stage) .parameter_text(.given_values(stage, settings, conditions))),
       periods = periods)
}
# ---------------------------------------------------------------------------
# running the model
# ---------------------------------------------------------------------------

#' Run the model
#'
#' Runs the model and returns a data frame, one row per hour of the environment (or per
#' output_interval_s). It takes the three objects as they are. The mode ("transient",
#' "steady_state" or "given"), the energy budget (deb) and behaviour (regulation; needs a
#' micro output) combine freely; without behaviour the animal stays in its usual place, the
#' parameters microhabitat (and shade_percent at the surface, water_depth_fraction in water).
#' @param environment model_environment() of a NicheMapR micro output or an environment table.
#' @param parameters the animal, model_parameters(), or a life cycle, model_life_cycle().
#' @param settings the run, model_settings().
#' @return a data frame with columns day_of_year, hour (and date when micro has calendar dates), the
#'   temperatures, every heat flux (W) and water flux (g/min), the water exchanged since the
#'   start (g), and with the energy budget its state and fluxes; attribute "info": how the run
#'   ended and the solver's steps.
#' @export
run_model <- function(environment, parameters = model_parameters(), settings = model_settings()) {
  .check_run(environment, parameters, settings, "run_model")
  if (is.null(environment$data)) stop("run_model: the environment has no weather: model_environment(micro) or model_environment(a table)", call. = FALSE)
  output <- .run_one(.run_spec(.model_input(environment), parameters, settings), parameters, settings)
  info <- attr(output, "info")
  if (identical(unname(info["stopped_early"]), "true")) {
    hint <- if (identical(unname(info["stop_reason"]), "lethal dehydration")) "; use on_lethal_dehydration = \"rehydrate\" in the settings to continue" else ""
    message(sprintf("the run stopped at %s after %.1f h%s", info[["stop_reason"]],
                    as.numeric(info[["stop_time_s"]]) / 3600, hint))
  }
  output
}

#' A microclimate, written for the command line
#'
#' Writes to the folder `dir` the microclimate of a NicheMapR micro output as the model
#' reads it (with the pond and the hourly food and water to drink of the environment) as CSV
#' files, and the environment conditions of the site (its soil and latitude from the micro
#' output, and those given) in `environment.txt`. The command-line program takes the folder
#' as its environment, with any parameters and settings:
#' `bin/ectophys PARAMETER_FILE DIR OUTPUT.csv [SETTINGS_FILE] [key=value ...]` (a run from a
#' microclimate: the animal has its places, behaviour and pond).
#' @param environment from model_environment(micro, ...): a NicheMapR micro output.
#' @param dir the folder, made if it does not exist.
#' @return `dir`, invisibly.
#' @examples
#' \dontrun{
#' write_model_input(model_environment(micro), "madison")
#' # then: bin/ectophys presets/lizard.txt madison out.csv regulation=temperature
#' }
#' @export
write_model_input <- function(environment, dir) {
  if (!inherits(environment, "ectophys_environment")) stop("write_model_input: environment must come from model_environment()", call. = FALSE)
  if (!.is_micro(environment)) stop("write_model_input: the environment must come from a NicheMapR micro output (a table is given to the command line as a CSV file)", call. = FALSE)
  input <- .microclimate_input(environment)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  .write_microclimate(input$climate, dir)
  text <- .parameter_text(input$conditions)
  writeLines(if (length(text)) paste(names(text), "=", text) else character(0), file.path(dir, "environment.txt"))
  invisible(dir)
}

#' How a run ended
#'
#' The information of a run (its mode, whether and why it stopped early, the hours in each
#' kind of place, ...), as Julia's run_info().
#' @param output an output of run_model(), run_models() or run_deb().
#' @return a named character vector.
#' @export
run_info <- function(output) attr(output, "info")

#' Many runs at once
#'
#' Many runs, each independent of the others, made by the model at once on `threads` threads
#' (the same as the command line's batch and Julia's run_models). Each of the three arguments
#' is one object or a list of them, recycled to the longest (as in mapply): for example one
#' environment, a list of animals of several sizes and one settings. A run that fails gives
#' its error (a condition) in its place, with a warning that names it.
#' @param environment,parameters,settings as for run_model(), or lists of them.
#' @param threads the number of threads.
#' @return a list of the outputs of run_model(), named as the longest list (or numbered).
#' @export
run_models <- function(environment, parameters, settings, threads = parallel::detectCores()) {
  as_list <- function(x, class_names) if (inherits(x, class_names)) list(x) else x
  environments <- as_list(environment, "ectophys_environment")
  animals <- as_list(parameters, c("ectophys_parameters", "ectophys_life_cycle"))
  runs <- as_list(settings, "ectophys_settings")
  lengths <- c(length(environments), length(animals), length(runs))
  if (any(lengths == 0)) stop("run_models: give at least one environment, animal and settings", call. = FALSE)
  n <- max(lengths)
  if (any(n %% lengths != 0)) stop("run_models: the lists must have lengths that divide the longest", call. = FALSE)
  pick <- function(x, i) x[[(i - 1) %% length(x) + 1]]
  # each run's inputs (a mistake in one is its error), then all of them at once, on threads
  specs <- lapply(seq_len(n), function(i) {
    tryCatch(.run_spec(.model_input(pick(environments, i)), pick(animals, i), pick(runs, i)), error = function(e) e)
  })
  prepared <- !vapply(specs, inherits, logical(1), what = "condition")
  outputs <- specs
  results <- .ectophys$model_runs_cpp(specs[prepared], max(1L, as.integer(threads)))
  outputs[prepared] <- Map(function(result, i) {
    if (is.character(result)) return(simpleError(paste0("ectophys: ", result)))
    .result_frame(result, pick(animals, i), pick(runs, i))
  }, results, which(prepared))
  longest <- list(environments, animals, runs)[[which.max(lengths)]]
  names(outputs) <- if (is.null(names(longest))) seq_len(n) else names(longest)
  failed <- vapply(outputs, inherits, logical(1), what = "condition")
  if (any(failed)) {
    warning("run_models: ", sum(failed), " of ", n, " runs failed: ",
            paste(names(outputs)[failed], collapse = ", "), call. = FALSE)
  }
  outputs
}

#' Run the energy budget alone
#'
#' Runs the energy budget (the DEB model, src/deb/) alone from a series of body temperatures
#' (C), in mode "given", with the DEB model of the settings (the standard one when they have
#' deb = "none"). temperature_C[i] and foraging[i] hold from time_s[i] to time_s[i + 1].
#' @param temperature_C the body temperatures (C).
#' @param parameters the animal, model_parameters().
#' @param settings the run, model_settings().
#' @param environment the conditions, e.g. the food, model_environment(deb_f = 0.8).
#' @param foraging TRUE or FALSE for each temperature: whether the animal forages.
#' @param step_s the time between temperatures (s), when time_s is not given.
#' @param time_s the times of the temperatures (s).
#' @return a data frame: row i is the state at time_s[i] and what happened over the interval
#'   that ended there.
#' @export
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

#' Body geometry
#'
#' The body geometry (areas, lengths, volume, internal conductances) for each standard mass.
#' @param parameters the animal, model_parameters().
#' @param standard_mass_g the standard masses (g); NULL: that of the parameters.
#' @return a data frame, one row per mass.
#' @examples
#' \dontrun{
#' body_geometry(model_parameters("lizard"), c(1, 10, 40))
#' }
#' @export
body_geometry <- function(parameters = model_parameters(), standard_mass_g = NULL) {
  if (!inherits(parameters, "ectophys_parameters")) stop("body_geometry: parameters must come from model_parameters()", call. = FALSE)
  if (is.null(standard_mass_g)) standard_mass_g <- parameters$standard_mass_g
  values <- .given_values(parameters, model_settings())
  .result_frame(.ectophys$body_geometry_cpp(.parameter_text(values), as.numeric(standard_mass_g)), parameters,
                model_settings())
}

#' Core temperature from a measured skin temperature
#'
#' The core temperature from Eq. 7 at steady state with the measured skin temperature
#' (column temperature_skin_C) of every row of an environment table (Tracy's Table 3).
#' @param environment model_environment() of a data frame with temperature_skin_C.
#' @param parameters the animal, model_parameters().
#' @param settings the run, model_settings().
#' @return a data frame, one row per row of the environment.
#' @export
core_from_skin <- function(environment, parameters = model_parameters(), settings = model_settings()) {
  .check_run(environment, parameters, settings, "core_from_skin")
  if (!is.data.frame(environment$data)) stop("core_from_skin: the environment must be a data frame with temperature_skin_C", call. = FALSE)
  values <- .given_values(parameters, settings, .run_conditions(environment))
  .result_frame(.ectophys$core_from_skin_cpp(.parameter_text(values), as.list(as.data.frame(.table_columns(environment$data)))),
                parameters, settings)
}

#' One body state
#'
#' One body state of the parameter body_states, as its text. The fields
#' (parameters/options.h, BodyState): exposed, contact and silhouette are factors on the
#' usual body; solar_absorptivity, skin_resistance_s_m and skin_wet_fraction replace the
#' parameter while the state is taken.
#' @param name its name, a single word of letters, digits and _.
#' @param exposed factor on the exposed area (not given: the skin not in contact).
#' @param contact factor on the area in contact.
#' @param silhouette factor on the silhouette (not given: as the visible area).
#' @param solar_absorptivity,skin_resistance_s_m,skin_wet_fraction replace the parameter
#'   while the state is taken.
#' @param when any of "hot", "cold" and "dry": the unmet needs for which behaviour tries it
#'   (none: only as the usual state, body_state).
#' @return the text of the state, e.g. "water_conserving exposed=0.764 when=dry".
#' @examples
#' body_state("water_conserving", exposed = 0.764, when = "dry")
#' @export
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
  text <- paste(c(name, paste0(names(fields), "=", vapply(fields, sprintf, character(1), fmt = "%.17g"))), collapse = " ")
  if (!is.null(when)) {
    if (!is.character(when) || !length(when) || !all(when %in% c("hot", "cold", "dry"))) {
      stop("body_state: when must be any of \"hot\", \"cold\" and \"dry\"", call. = FALSE)
    }
    text <- paste0(text, " when=", paste(unique(when), collapse = "+"))
  }
  text
}

#' One decision of behaviour, explained
#'
#' One decision of behaviour at one hour of a micro environment, for an animal in a given
#' state. Its usual place (the parameters microhabitat and shade_percent) is, as in
#' run_model(), where it returns to.
#' @param environment model_environment() of a NicheMapR micro output.
#' @param parameters the animal, model_parameters().
#' @param settings the run, model_settings().
#' @param day_of_year,hour the day of the year and the hour (0-23).
#' @param now the state of the animal: list(temperature_core_C (needed), hydration = 1,
#'   microhabitat = "surface", shade_percent = 0 (at the surface), water_depth_fraction = 0
#'   (in water), time_since_contact_s = 3600).
#' @return a list of class ectophys_explanation, printed as a report: steps, every step of
#'   the rules in words, in the order taken, with the numbers it compared; options, a data
#'   frame of every option predicted, in order, with the step that predicted it, its
#'   predicted temperature at the end of the hour (for the threshold rules, its steady
#'   state), its steady state, hydration and shortfalls, and chosen, which marks the choice;
#'   place, the place chosen, in words.
#' @export
explain_behaviour <- function(environment, parameters, settings, day_of_year, hour, now) {
  .check_run(environment, parameters, settings, "explain_behaviour")
  if (!.has_microclimate(environment)) stop("explain_behaviour: the environment must have a microclimate (a NicheMapR micro output or a folder)", call. = FALSE)
  if (is.null(now$temperature_core_C)) stop("explain_behaviour: now must give temperature_core_C", call. = FALSE)
  # the conditions as in a run; the hour, and the defaults of now, found by the model
  input <- .microclimate_input(environment)
  values <- .given_values(parameters, settings, input$conditions)
  result <- .ectophys$explain_behaviour_cpp(.parameter_text(values), input$climate,
                                            c(list(day_of_year = day_of_year, hour = hour), now))
  structure(list(steps = result$steps, options = as.data.frame(result$options), place = result$place,
                 day_of_year = day_of_year, hour = hour, now = now),
            class = "ectophys_explanation")
}

#' @export
#' @noRd
print.ectophys_explanation <- function(x, ...) {
  cat("Behaviour at day ", x$day_of_year, ", hour ", x$hour, "\n\n", sep = "")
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

#' The environment of the usual place
#'
#' The environment table where an animal is when it does not move (its usual place: the
#' parameters microhabitat, shade_percent and water_depth_fraction), from a micro
#' environment: what run_model() runs without behaviour with these settings (in water the
#' substrate conductivity is that of the water by the setting water_properties).
#' @param environment model_environment() of a NicheMapR micro output.
#' @param parameters the animal, model_parameters().
#' @param settings the run, model_settings().
#' @return a data frame, one row per hour (with the soil of the place: its water potential,
#'   conductivity and Campbell hydraulics, where the microclimate gives them).
#' @export
environment_at <- function(environment, parameters = model_parameters(), settings = model_settings()) {
  if (!inherits(environment, "ectophys_environment") || !.has_microclimate(environment)) {
    stop("environment_at: the environment must be model_environment() of a NicheMapR micro output or a microclimate folder", call. = FALSE)
  }
  if (!inherits(parameters, "ectophys_parameters")) stop("environment_at: parameters must come from model_parameters()", call. = FALSE)
  if (!inherits(settings, "ectophys_settings")) stop("environment_at: settings must come from model_settings()", call. = FALSE)
  input <- .microclimate_input(environment)
  values <- .given_values(parameters, settings, input$conditions)
  as.data.frame(.ectophys$place_environment_cpp(.parameter_text(values), input$climate))
}

# ---- running (internal) ----

.check_run <- function(environment, parameters, settings, caller) {
  if (!inherits(environment, "ectophys_environment")) stop(caller, ": environment must come from model_environment()", call. = FALSE)
  life_cycle <- caller == "run_model"  # the only one that runs a life cycle
  if (!inherits(parameters, if (life_cycle) c("ectophys_parameters", "ectophys_life_cycle") else "ectophys_parameters")) {
    stop(caller, ": parameters must come from model_parameters()", if (life_cycle) " or model_life_cycle()", call. = FALSE)
  }
  if (!inherits(settings, "ectophys_settings")) stop(caller, ": settings must come from model_settings()", call. = FALSE)
}

# Every value as text, as the C++ code reads it (numbers with 15 digits, logicals as
# true/false, vectors joined by commas).
.parameter_text <- function(values) {
  vapply(names(values), function(name) {
    value <- values[[name]]
    if (is.logical(value)) value <- tolower(as.character(value))
    if (is.numeric(value)) value <- sprintf("%.17g", value) # every digit: read back exactly
    paste(value, collapse = ",")
  }, character(1))
}

# The values the C++ code is given: the parameters, the settings and the environment conditions
# (those of the micro output, then those given) that differ from its defaults, which it has
# itself, exactly (the parameter table writes some with 10 digits, as 2/3).
.given_values <- function(parameters, settings, conditions = list()) {
  values <- c(.unclass_values(parameters), .unclass_values(settings), conditions)
  defaults <- model_defaults()
  values[!mapply(identical, values, defaults[names(values)])]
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

# The environment conditions of a run: those of the site of the micro output (`site`, from
# .site_conditions()), then those given; without those used to build the microclimate of a
# micro output (the pond, the diffuse fraction).
.run_conditions <- function(environment, site = NULL) {
  conditions <- site
  conditions[names(environment$conditions)] <- environment$conditions
  conditions[c(.pond_names, "solar_diffuse_fraction")] <- NULL
  if (is.null(conditions)) list() else conditions
}

# The pond of an environment: its hourly conditions (from a run of aquaclim, or measured).
.pond_names <- c("water_depth_cm", "temperature_water_profile_C", "water_ice_m")
.pond <- function(environment) {
  pond <- environment$conditions[intersect(.pond_names, names(environment$conditions))]
  pond[lengths(pond) > 0]
}

# What the model is given from an environment: list(environment = <the columns of a table>,
# microclimate = <its values, or the path of a folder>, conditions); one of the first two.
.model_input <- function(environment) {
  if (.has_microclimate(environment)) {
    input <- .microclimate_input(environment)
    return(list(environment = NULL, microclimate = input$climate, conditions = input$conditions))
  }
  if (length(.pond(environment))) stop("run_model: a pond goes with a NicheMapR micro output; an environment table gives the water temperature where the animal is (temperature_water_C)", call. = FALSE)
  if (!is.null(environment$conditions$solar_diffuse_fraction)) stop("run_model: solar_diffuse_fraction goes with a NicheMapR micro output; an environment table gives its direct and scattered sun (solar_direct_W_m2, solar_scattered_W_m2)", call. = FALSE)
  list(environment = .table_columns(environment$data), microclimate = NULL, conditions = .run_conditions(environment))
}

# an environment table as the model reads it: its dates (a POSIXct column date) as date_s
.table_columns <- function(table) {
  if (inherits(table$date, "POSIXt")) {
    table$date_s <- .clock_seconds(table$date)
    table$date <- NULL
  }
  table
}

# A run as the library is given it (src/apps/r_glue.c, give_run): the parameters as text, the
# environment's columns or the microclimate (with the conditions given hourly), the life cycle.
.run_spec <- function(input, parameters, settings) {
  conditions <- .check_values(input$conditions, "environment", "conditions")
  with_microclimate <- !is.null(input$microclimate)
  hourly <- .hourly_conditions(conditions, if (with_microclimate) input$microclimate else as.list(as.data.frame(input$environment)))
  conditions <- hourly$conditions
  microclimate <- if (with_microclimate) hourly$data
  columns <- if (!with_microclimate) hourly$data
  if (inherits(parameters, "ectophys_life_cycle")) {
    cycle <- .life_cycle_text(parameters, settings, conditions)
    return(list(parameters = NULL, environment = columns, microclimate = microclimate, life_cycle = cycle))
  }
  list(parameters = .parameter_text(.given_values(parameters, settings, conditions)), environment = columns,
       microclimate = microclimate, life_cycle = NULL)
}

# a run of the library, as a data frame
.run_one <- function(spec, parameters, settings) .result_frame(.ectophys$model_run_cpp(spec), parameters, settings)

# a run from a table or a microclimate in the C++ code's names (the regression tests)
.run_ectophys <- function(table, parameters, settings, conditions = list(), microclimate = NULL) {
  input <- list(environment = table, microclimate = microclimate, conditions = conditions)
  .run_one(.run_spec(input, parameters, settings), parameters, settings)
}

# The conditions given hourly (the food deb_X and deb_X_<kind>, the water to drink
# drinking_water_available; one value per hour or row) go, under their names, with the hours
# of the environment: into the microclimate or the columns of the table (data); the C++ code
# chooses the food of each place (food_density) and checks the lengths. A folder has them in
# its climate.csv. Returns list(conditions without them, data with them).
.hourly_conditions <- function(conditions, data) {
  hourly <- names(conditions)[lengths(conditions) > 1 & grepl("^deb_X|^drinking_water_available$", names(conditions))]
  if (length(hourly)) {
    if (is.character(data)) stop("hourly conditions (", paste(hourly, collapse = ", "), ") of a microclimate folder go into its climate.csv", call. = FALSE)
    data[hourly] <- conditions[hourly]
    conditions[hourly] <- NULL
  }
  list(conditions = conditions, data = data)
}

# ---------------------------------------------------------------------------
# Add-my-Pet and NicheMapR micro outputs
# ---------------------------------------------------------------------------

#' An entry of Add-my-Pet
#'
#' An entry of the Add-my-Pet collection (allStat.Rda, from the Add-my-Pet website) as a
#' named list with the collection's names (p.Am, E.Hb, L.i, ...). The collection is read
#' once per session.
#' @param species as in the collection, with a space, a dot or an underscore ("Ichthyosaura
#'   alpestris"); or the results file of an entry or of an estimation of one's own
#'   (results_<species>.mat, from the entry's page or from DEBtool), whose parameters are
#'   read (p.Am filled in by amp_parameters()).
#' @param file the collection.
#' @return a named list.
#' @export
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

#' The parameters of an Add-my-Pet entry
#'
#' The DEB parameters of an Add-my-Pet entry on an animal. The parameters of the model are
#' named deb_ + their Add-my-Pet symbol, in its units, so they map one to one; p_Am is z p_M
#' / kappa when the entry has no p_Am; the composition vectors are built from n_CX ... n_NP,
#' and the decline outside T_L - T_H is switched off when the entry has no T_L or T_H. E_0
#' is left to be computed (it follows from the parameters), and the food level f of the
#' entry's data is not taken (the food is a condition of the environment, deb_f).
#' @param species a species name (read with amp_entry() from the collection in `file`), a
#'   DEBtool results_<species>.mat file (an estimation of one's own, read with R.matlab), or
#'   an entry as a named list (names such as "p.Am" or "p_Am").
#' @param base as for model_parameters() (a preset name, a file or a model_parameters()
#'   object; nothing = the built-in defaults).
#' @param sex "male" gives the male of an entry with a male zoom factor z_m (deb_z_m), as
#'   Add-my-Pet estimates males: the surface-specific rates times z_m / z (\{p_Am\}, so [E_m]
#'   = \{p_Am\} / v too, and the gut's \{p_Xm\}), the puberty threshold of the males E_Hpm when
#'   the entry has it, and the reproduction buffer released continuously (deb_reproduction =
#'   continuous), not as clutches. When and where he releases it (the breeding season) is set
#'   by spawning_places, in a period of model_life_cycle().
#' @param file the Add-my-Pet collection.
#' @return a model_parameters() object.
#' @examples
#' \dontrun{
#' newt <- amp_parameters("Ichthyosaura alpestris", base = "newt")
#' male <- amp_parameters("results_Ichthyosaura_alpestris.mat", base = "newt", sex = "male")
#' }
#' @export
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

# ---- the micro output as the C++ code reads it (internal) ----

# Dates as the model reads them: the seconds since 1970-01-01 of the date and time on the clock
# of their time zone without summer time (written back as text by the model, "2015-07-01
# 13:00"), so that they follow the hours one by one: the zone's standard offset is the
# smaller of January's and July's.
.clock_seconds <- function(dates) {
  zone <- attr(as.POSIXlt(dates[1]), "tzone")[1]
  year <- format(dates[1], "%Y")
  offset_s <- function(day) {
    at <- as.POSIXct(paste0(year, "-", day, " 12:00"), tz = zone)
    as.numeric(as.POSIXct(format(at, "%Y-%m-%d %H:%M:%S"), tz = "UTC")) - as.numeric(at)
  }
  as.numeric(dates) + min(offset_s("01-01"), offset_s("07-01"))
}

# The site of a micro output as environment conditions: the latitude (the breeding season of
# the energy budget). The soil goes into the microclimate, by depth.
.site_conditions <- function(micro) {
  if (is.list(micro) && length(micro$longlat) >= 2) list(latitude_deg = micro$longlat[[2]])
}

# What the model is given from an environment with a microclimate: the microclimate (that of a
# micro output, with its pond, its soil by depth and the conditions given hourly; or the path of
# a microclimate folder) and the other conditions.
.microclimate_input <- function(environment) {
  conditions <- .check_values(.run_conditions(environment, .site_conditions(environment$data)), "environment", "conditions")
  if (.is_folder(environment)) {
    given <- intersect(c(.pond_names, "solar_diffuse_fraction"), names(environment$conditions))
    if (length(given)) stop("model_environment: ", paste(given, collapse = ", "), " of a microclimate folder are in its files (the pond's CSV files, site.csv)", call. = FALSE)
    return(list(climate = as.character(environment$data), conditions = conditions))
  }
  climate <- .microclimate_from_micro(environment$data, .condition(environment, "solar_diffuse_fraction"),
                                      .pond(environment), conditions)
  hourly <- .hourly_conditions(conditions, climate)
  list(climate = hourly$data, conditions = hourly$conditions)
}

# The rain of every hour (mm) from NicheMapR's RAINFALL: hourly as given, or daily (one
# value per day, micro_global) spread evenly over the 24 hours of the day; none otherwise.
.hourly_rainfall <- function(rainfall, hours, day) {
  if (length(rainfall) == hours) return(as.numeric(rainfall))
  if (length(rainfall) == max(day)) return(as.numeric(rainfall)[day] / 24)
  numeric(0)
}

# The microclimate of a NicheMapR micro_* output as the C++ code reads it (the names of
# src/environment/microhabitats.h; soil profiles as hour x node matrices), with the pond
# of the environment (`pond`, hourly conditions from a run of aquaclim, or measured).
.microclimate_from_micro <- function(micro, diffuse_fraction = 0.15, pond = list(), conditions = list()) {
  met <- as.data.frame(micro$metout)
  hours <- nrow(met)
  depths <- if (is.null(micro$DEP)) numeric(0) else micro$DEP
  # the soil's Campbell hydraulics at each depth: NicheMapR gives them at the 2n - 1 nodes of
  # its soil, the depths being every other one; a condition given is the soil at every depth
  campbell <- function(name, values, scale = identity) {
    if (!is.null(conditions[[name]])) return(rep(conditions[[name]], length(depths)))
    if (is.null(values) || !length(depths)) return(NULL)
    if (length(values) == 2 * length(depths) - 1) values <- values[seq(1, length(values), 2)]
    scale(rep_len(values, length(depths)))
  }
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
         depths_cm = depths,
         soil_air_entry_J_kg = campbell("soil_air_entry_J_kg", micro$PE, function(x) -abs(x)),
         soil_campbell_b = campbell("soil_campbell_b", micro$BB),
         soil_saturated_conductivity_kg_s_per_m3 = campbell("soil_saturated_conductivity_kg_s_per_m3", micro$KS),
         soil_bulk_density_Mg_m3 = campbell("soil_bulk_density_Mg_m3", micro$BD),
         soil_mineral_density_Mg_m3 = campbell("soil_mineral_density_Mg_m3", micro$DD),
         # the pond, hourly, for the microhabitat "water": the depth (cm; 0 = dry) and the
         # water temperature at evenly spaced depth fractions (C; an hour x point matrix, from
         # a run of aquaclim, run_aqua(), or measured; a vector = uniform water)
         water_depth_cm = hourly_pond("water_depth_cm"),
         water_ice_m = hourly_pond("water_ice_m"),  # the ice on the pond (m)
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
         # the calendar: the day of the year, the hour and, with real dates, the date
         day_of_year = if (is.null(met$DOY)) numeric(0) else met$DOY,
         hour = if (is.null(met$TIME)) numeric(0) else met$TIME / 60,
         date_s = if (inherits(micro$dates, "POSIXt") && length(micro$dates) == hours) .clock_seconds(micro$dates) else numeric(0)),
    side("open_", micro$metout, "soil", "humid", "soilpot", "tcond"),
    side("shaded_", micro$shadmet, "shadsoil", "shadhumid", "shadpot", "shadtcond"))
}

# A microclimate (that of .microclimate_from_micro()) as the files of a folder, as the command
# line reads them (src/environment/microclimate_input.h): climate.csv (a column per hourly
# value), site.csv (the numbers), depths_cm.csv (the depths and the soil's hydraulics at each),
# and a file per hour x node table. Numbers
# with 17 digits, so that they are read back exactly.
.write_microclimate <- function(climate, dir) {
  climate <- climate[lengths(climate) > 0]
  write <- function(columns, file) {
    rows <- do.call(paste, c(lapply(columns, function(x) sprintf("%.17g", x)), sep = ","))
    writeLines(c(paste(names(columns), collapse = ","), rows), file.path(dir, file))
  }
  site <- c("elevation_m", "ground_reflectivity", "diffuse_fraction")
  # the depths, and the soil's Campbell hydraulics at each
  by_depth <- intersect(c("depths_cm", "soil_air_entry_J_kg", "soil_campbell_b", "soil_saturated_conductivity_kg_s_per_m3",
                          "soil_bulk_density_Mg_m3", "soil_mineral_density_Mg_m3"), names(climate))
  tables <- names(climate)[vapply(climate, is.matrix, logical(1))]
  write(climate[site], "site.csv")
  write(climate[by_depth], "depths_cm.csv")
  for (name in tables) {
    table <- climate[[name]]
    columns <- lapply(seq_len(ncol(table)), function(j) table[, j])
    # the depth of each column (cm), or its depth fraction in the pond
    names(columns) <- if (name == "temperature_water_profile_C") {
      paste0("fraction_", format(seq(0, 1, length.out = ncol(table)), trim = TRUE, drop0trailing = TRUE))
    } else {
      paste0(format(climate$depths_cm, trim = TRUE, drop0trailing = TRUE), "cm")
    }
    write(columns, paste0(name, ".csv"))
  }
  write(climate[setdiff(names(climate), c(site, by_depth, tables))], "climate.csv")
}

#' Tracy's units in SI
#'
#' Conversions of the units of Tracy (1976) to SI: radiation (cal cm-2 min-1 to W m-2),
#' speed (cm/s to m/s), water potential (mbar to J/kg), soil hydraulic conductivity
#' (g cm-1 min-1 mbar-1 to kg s-1 m-3) and diffusivity (cm2/min to m2/s); and the radiation of
#' a black body at a temperature (W m-2).
#' @param x a value in Tracy's units.
#' @param temperature_C a temperature (C).
#' @return the value in SI units.
#' @name tracy_units
NULL
#' @rdname tracy_units
#' @export
cal_cm2_min_to_W_m2 <- function(x) x * 4.184 / (1e-4 * 60)
#' @rdname tracy_units
#' @export
cm_s_to_m_s <- function(x) x / 100
#' @rdname tracy_units
#' @export
millibar_to_J_kg <- function(x) x * 0.1
#' @rdname tracy_units
#' @export
g_cm_min_mb_to_kg_s_per_m3 <- function(x) x * 1e-3 / (1e-2 * 60 * 0.1)
#' @rdname tracy_units
#' @export
cm2_min_to_m2_s <- function(x) x * 1e-4 / 60
#' @rdname tracy_units
#' @export
blackbody_W_m2 <- function(temperature_C) 5.670367e-8 * (temperature_C + 273.15)^4

#' Relative humidity from a psychrometer
#'
#' Relative humidity (\%) from dry- and wet-bulb temperatures (the psychrometer equation of
#' the routine WETAIR of Tracy et al. 2016, Properties of air).
#' @param dry_bulb_C,wet_bulb_C the temperatures (C).
#' @param pressure_Pa the air pressure (Pa).
#' @return the relative humidity (\%).
#' @export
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

# Loaded as a package. Installed from the package built by ./build.sh rpackage, it is
# self-contained: its model was compiled when it was installed (libs/), and its presets are in
# its folder. Loaded from the ectophys folder (devtools::load_all("ectophys/r")), the model is
# compiled from the folder above the package's (or the environment variable ECTOPHYS_DIR).
.onLoad <- function(libname, pkgname) {
  own <- system.file(package = pkgname)
  if (dir.exists(file.path(own, "presets")) && dir.exists(file.path(own, "libs"))) {
    .ectophys$installed <- TRUE
    .ectophys$dir <- own
    .bind_model(library.dynam(pkgname, pkgname, libname))
    return(invisible())
  }
  candidates <- c(Sys.getenv("ECTOPHYS_DIR"), dirname(own))
  found <- candidates[nzchar(candidates) & file.exists(file.path(candidates, "src", "apps", "ectophys.h"))]
  if (!length(found)) stop("ectophys: the model folder was not found; set ECTOPHYS_DIR to it", call. = FALSE)
  .ectophys$dir <- normalizePath(found[1])
  load_ectophys()
}

.onUnload <- function(libpath) {
  if (isTRUE(.ectophys$installed)) library.dynam.unload("ectophys", libpath)
}

# compile (first time only) and load the model: here when this file is sourced, in .onLoad
# when it is loaded as a package
if (!isNamespace(topenv())) load_ectophys()
