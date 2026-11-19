# Writes docs/values.md, the table of every parameter of a run, from model_values():
#   Rscript docs/make_values.R
script <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
docs_dir <- normalizePath(dirname(sub("^--file=", "", script)))
source(file.path(docs_dir, "..", "r", "R", "ectophys.R"))
v <- model_values()
row <- function(x) sprintf("| `%s` | %s | %s | %s | %s | %s |", x$name, x$topic, x$type,
                           ifelse(x$default == "", "", paste0("`", x$default, "`")), x$allowed,
                           gsub("|", "\\|", x$description, fixed = TRUE))
part <- function(group, title, text) c(paste("##", title), "", text, "", "| name | topic | type | default | allowed | description |",
                                      "|---|---|---|---|---|---|", row(v[v$group == group, ]), "")
writeLines(c("# The parameters of a run", "",
             "Written by `docs/make_values.R` from `model_values()` (also `bin/ectophys --defaults`). An empty",
             "default is an empty list, or a value that is not given.", "",
             part("animal_parameters", "Animal parameters", "The animal: its body, skin, physiology, limits, behaviour and energy budget (`model_parameters()`)."),
             part("run_settings", "Run settings", "How the run is solved, which processes are on and which formulations are used (`model_settings()`)."),
             part("environment_conditions", "Environment conditions", "What a microclimate or a table does not give: soil, substrate, the pond, food, water to drink (`model_environment()`).")),
           file.path(docs_dir, "values.md"))
