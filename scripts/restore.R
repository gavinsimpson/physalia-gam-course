# Restore the authoring environment. Some CRAN glmmTMB binaries were compiled
# against a different TMB version; rebuild only that package when necessary.
renv::restore(prompt = FALSE)
mismatch <- FALSE
withCallingHandlers(
  loadNamespace('glmmTMB'),
  warning = function(w) {
    if (grepl('package version mismatch', conditionMessage(w), fixed = TRUE)) {
      mismatch <<- TRUE
      invokeRestart('muffleWarning')
    }
  }
)
if (mismatch) {
  unloadNamespace('glmmTMB')
  options(pkgType = 'source', renv.config.cache.enabled = FALSE)
  renv::rebuild('glmmTMB', prompt = FALSE)
  message('Rebuilt glmmTMB against the pinned TMB; package versions are unchanged.')
}
renv::status()
