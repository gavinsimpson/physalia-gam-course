# Update deliberately after a successful full refresh. This records the authoring
# environment, not the smaller set of packages participants need to install.
stopifnot(file.exists('_quarto.yml'))
inputs <- yaml::read_yaml('_quarto.yml')$project$render
found <- renv::dependencies(c(inputs, 'scripts'), progress = FALSE, errors = 'fatal')$Package
# Packages loaded from character vectors and optional graphics backends.
extra <- c('renv', 'quarto', 'yaml', 'xml2', 'zip', 'knitr', 'here', 'systemfonts',
           'svglite', 'ragg', 'gifski', 'readr', 'dplyr', 'ggplot2', 'mgcv', 'gratia',
           'janitor', 'marginaleffects', 'multcomp', 'palmerpenguins', 'gamair')
packages <- sort(unique(c(found, extra)))
packages <- setdiff(packages, c('base', 'datasets', 'graphics', 'grDevices', 'grid',
                              'methods', 'parallel', 'splines', 'stats', 'tools', 'utils'))
description <- matrix(c("physalia.gam.course", "0.1.0",
                        "Authoring Environment for the Physalia GAM Course",
                        paste(packages, collapse = ",\n    ")), nrow = 1L,
                      dimnames = list(NULL, c("Package", "Version", "Title", "Imports")))
write.dcf(description, file = "DESCRIPTION", width = 80)
renv::settings$snapshot.type("explicit")
renv::snapshot(packages = packages, prompt = FALSE)
