#!/usr/bin/env Rscript
# All commands are run from the course root. Keep orchestration in R.
args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args)) args[1] else "site"
stopifnot(file.exists("_quarto.yml"))
root <- normalizePath(".")
decks <- sprintf("day-%d/index.qmd", 1:5)
config <- yaml::read_yaml("_quarto.yml")
inputs <- config$project$render
exercises <- inputs[grepl("^(day-[1-5]|tutorials)/", inputs) &
                    !basename(inputs) %in% c("index.qmd", "materials.qmd")]
render <- function(input, refresh = FALSE) {
  quarto::quarto_render(input, use_freezer = !refresh, cache_refresh = refresh,
                        metadata = if (refresh) list(execute = list(freeze = FALSE)) else NULL,
                        as_job = FALSE)
}
source("scripts/extract.R")
purl <- function(files = decks) {
  for (f in files) extract_deck(f)
}
bundle <- function() {
  dir.create("downloads", showWarnings = FALSE)
  stage <- tempfile("gam-course-"); dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE))
  files <- c(inputs, "course.Rproj", "README.md", "LICENSE", "_quarto.yml",
             "_metadata-slides.yml", "_variables.yml", "Makefile", "DESCRIPTION",
             list.files("data", recursive = TRUE, full.names = TRUE),
             list.files("styles", recursive = TRUE, full.names = TRUE),
             list.files("scripts", pattern = "\\.R$", full.names = TRUE),
             list.files("docs", recursive = TRUE, full.names = TRUE),
             list.files("templates", recursive = TRUE, full.names = TRUE),
             "tutorials/README.md", "tutorials/_metadata.yml",
             list.files("tutorials/resources", recursive = TRUE, full.names = TRUE),
             list.files("tutorials/_extensions", recursive = TRUE, full.names = TRUE))
  files <- c(files, unlist(lapply(sprintf("day-%d",1:5), function(d) c(
    list.files(d, pattern = "\\.R$", full.names = TRUE),
    list.files(file.path(d,"resources"), recursive = TRUE, full.names = TRUE)))))
  files <- unique(files[file.exists(files)])
  for (f in files) {
    dir.create(dirname(file.path(stage,f)), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(f, file.path(stage,f), overwrite = TRUE)) stop("Failed to copy ",f)
  }
  stopifnot(file.copy("docs/participant-bundle.md", file.path(stage, "README.md"), overwrite = TRUE))
  zip::zipr(file.path(root, "downloads/gam-course.zip"), files, root = stage, mode = "mirror")
}
copy_scripts <- function(files = decks) {
  for (f in sub("\\.qmd$", ".R", files)) {
    dest <- file.path("_site", f)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(f, dest, overwrite = TRUE))
  }
}
site <- function(refresh = FALSE) {
  purl()
  # Downloads exist before rendering, so Quarto can resolve their links.
  bundle()
  if (refresh) {
    # A clean freezer plus cache refresh also exercises every document.
    unlink("_freeze", recursive = TRUE)
  }
  render(".", refresh)
  # Rendering can regenerate animation files. Repackage the final assets.
  bundle()
  dir.create("_site/downloads", recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy("downloads/gam-course.zip", "_site/downloads/gam-course.zip", overwrite=TRUE))
  copy_scripts()
  file.create("_site/.nojekyll")
  source("scripts/check-site.R", local = TRUE)
}
if (target == "site") site() else if (target == "refresh") site(TRUE) else if (target == "slides") { for (f in decks) render(f); purl(); copy_scripts() } else if (grepl("^day-[1-5]$", target)) {
  f <- paste0(target, "/index.qmd"); render(f); purl(f); copy_scripts(f)
} else if (target == "exercises") { for (f in exercises) render(f) } else if (target == "purl") purl() else if (target == "preview") { purl(); bundle(); system2(quarto::quarto_path(), c("preview", ".", "--no-browser")) } else if (target == "check") source("scripts/check-site.R", local = TRUE) else if (target == "publish") {
  # Publish reviewed source only. Local generated files are gitignored.
  dirty <- system2("git", c("status", "--porcelain"), stdout = TRUE)
  branch <- system2("git", c("branch", "--show-current"), stdout = TRUE)
  if (length(dirty) || !identical(branch, "main"))
    stop("Publish from a clean, reviewed main checkout after merging the feature branch.")
  site()
  status <- system2(quarto::quarto_path(), c("publish", "gh-pages", "--no-render", "--no-browser"))
  if (status != 0) stop("Publishing failed.")
} else stop("Unknown target: ", target)
