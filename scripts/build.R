#!/usr/bin/env Rscript
# All commands are run from the course root. Keep orchestration in R.
args <- commandArgs(trailingOnly = TRUE)
target <- if (length(args)) args[1] else "site"
stopifnot(file.exists("_quarto.yml"))
decks <- c(sprintf("day-%d/index.qmd", 1:5), "extras/extras.qmd")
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
check_publish_scripts <- function() {
  scripts <- deck_script(decks)
  committed <- system2("git", c("ls-tree", "-r", "--name-only", "HEAD", "--", scripts),
                       stdout = TRUE)
  changes <- system2("git", c("status", "--porcelain", "--no-renames", "--", scripts),
                     stdout = TRUE)
  # Porcelain v1 prefixes each path with two status columns and a space.
  pending <- union(setdiff(scripts, committed), substring(changes, 4L))
  fix <- "\nRun 'make purl', review the scripts and commit them before publishing."
  if (length(pending)) {
    stop("Missing or uncommitted slide scripts: ", paste(pending, collapse = ", "),
         fix, call. = FALSE)
  }

  # Compare fresh output without overwriting any of the checked-in scripts.
  tmp <- tempfile(fileext = ".R")
  on.exit(unlink(tmp))
  stale <- vapply(decks, function(deck) {
    extract_deck(deck, output = tmp)
    hashes <- tools::md5sum(c(tmp, deck_script(deck)))
    !isTRUE(hashes[1] == hashes[2])
  }, logical(1))
  if (any(stale)) {
    stop("Out-of-date slide scripts: ", paste(scripts[stale], collapse = ", "),
         fix, call. = FALSE)
  }
}
copy_scripts <- function(files = decks) {
  for (f in deck_script(files)) {
    dest <- file.path("_site", f)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    stopifnot(file.copy(f, dest, overwrite = TRUE))
  }
}
site <- function(refresh = FALSE, regenerate = TRUE) {
  if (regenerate) purl()
  if (refresh) {
    # A clean freezer plus cache refresh also exercises every document.
    unlink("_freeze", recursive = TRUE)
  }
  render(".", refresh)
  copy_scripts()
  file.create("_site/.nojekyll")
  source("scripts/check-site.R", local = TRUE)
}
if (target == "site") site() else if (target == "refresh") site(TRUE) else if (target == "slides") { for (f in decks) render(f); purl(); copy_scripts() } else if (target %in% dirname(decks)) {
  f <- decks[dirname(decks) == target]
  render(f)
  purl(f)
  copy_scripts(f)
} else if (target == "exercises") { for (f in exercises) render(f) } else if (target == "purl") purl() else if (target == "preview") { purl(); system2(quarto::quarto_path(), c("preview", ".", "--no-browser")) } else if (target == "check") source("scripts/check-site.R", local = TRUE) else if (target == "publish") {
  check_publish_scripts()
  dirty <- system2("git", c("status", "--porcelain"), stdout = TRUE)
  branch <- system2("git", c("branch", "--show-current"), stdout = TRUE)
  if (length(dirty) || !identical(branch, "main"))
    stop("Publish from a clean, reviewed main checkout after merging the feature branch.")
  site(regenerate = FALSE)
  status <- system2(quarto::quarto_path(), c("publish", "gh-pages", "--no-render", "--no-browser"))
  if (status != 0) stop("Publishing failed.")
} else stop("Unknown target: ", target)
