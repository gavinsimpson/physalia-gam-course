# Use the same bundled fonts for R figures and browser text, without requiring
# a system-wide font installation. svglite and ragg use systemfonts' registry.
font_dir <- here::here('styles', 'fonts')
for (family in c('Fira Sans', 'Fira Sans Condensed')) {
  if (family %in% systemfonts::system_fonts()$family) next
  stem <- gsub(' ', '', family, fixed = TRUE)
  systemfonts::register_font(
    family,
    plain = file.path(font_dir, paste0(stem, '-Regular.ttf')),
    bold = file.path(font_dir, paste0(stem, '-Bold.ttf')),
    italic = file.path(font_dir, paste0(stem, '-Italic.ttf')),
    bolditalic = file.path(font_dir, paste0(stem, '-BoldItalic.ttf'))
  )
}
