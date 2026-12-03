# Run explicitly from the project root; normal renders never fetch teaching data.
stopifnot(file.exists('_quarto.yml'))
fetch <- function(url, path, validate = function(path) TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile()
  on.exit(unlink(tmp))
  download.file(url, tmp, mode = 'wb', quiet = TRUE)
  stopifnot(isTRUE(validate(tmp)))
  if (!file.copy(tmp, path, overwrite = TRUE)) stop('Could not save ', path)
}
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || args[1] == 'data') {
  fetch('https://www.metoffice.gov.uk/hadobs/hadcrut4/data/current/time_series/HadCRUT.4.6.0.0.annual_nh.txt',
        'data/hadcrut4-annual.txt', validate = function(path) {
          d <- read.table(path)
          ncol(d) == 12 && min(d[[1]]) == 1850 && all(is.finite(as.matrix(d)))
        })
}
if (length(args) && args[1] == 'fonts') {
  base <- 'https://raw.githubusercontent.com/google/fonts/main/ofl/'
  for (family in c('firasans', 'firasanscondensed')) {
    stem <- if (family == 'firasans') 'FiraSans' else 'FiraSansCondensed'
    for (style in c('Regular', 'Italic', 'Bold', 'BoldItalic')) {
      name <- paste0(stem, '-', style, '.ttf')
      fetch(paste0(base, family, '/', name), file.path('styles/fonts', name))
    }
    fetch(paste0(base, family, '/OFL.txt'), file.path('styles/fonts', paste0(stem, '-OFL.txt')))
  }
  fetch(paste0(base, 'firacode/FiraCode%5Bwght%5D.ttf'), 'styles/fonts/FiraCode.ttf')
  fetch(paste0(base, 'firacode/OFL.txt'), 'styles/fonts/FiraCode-OFL.txt')
}
