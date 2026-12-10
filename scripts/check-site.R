# Validate the static output. No network requests are needed.
stopifnot(dir.exists("_site"))
root_output <- normalizePath("_site")
expected <- sub("\\.qmd$", ".html", yaml::read_yaml("_quarto.yml")$project$render)
deck_pages <- c(sprintf("day-%d/index.html", 1:5), "extras/extras.html")
deck_scripts <- sub("\\.html$", ".R", deck_pages)
required <- c(expected, deck_scripts)
missing <- required[!file.exists(file.path(root_output, required))]
if (length(missing)) stop("Missing output: ", paste(missing, collapse = ", "))
failures <- character()
course_zip <- "https://github.com/gavinsimpson/physalia-gam-course/archive/refs/heads/main.zip"
tutorial_data <- c("tutorials/belgium-aids-live.html" = "../data/belgium-aids.csv",
                   "tutorials/global-temperature-live.html" = "resources/hadcrut4-nh-annual.csv",
                   "tutorials/south-pole-co2-live.html" = "../data/south_pole.csv",
                   "tutorials/ozone-live.html" = "../data/ozone.csv",
                   "tutorials/quail-growth-live.html" = "../data/quail-growth.csv",
                   "tutorials/quail-hgam-live.html" = "../data/quail-growth.csv")
for (f in expected) {
  path <- file.path(root_output, f)
  doc <- xml2::read_html(path)
  if (f %in% c("preparation.html", "day-1/index.html", "day-5/index.html") &&
      !course_zip %in% xml2::xml_attr(xml2::xml_find_all(doc, "//a[@href]"), "href")) {
    failures <- c(failures, paste(f, "is missing the GitHub course download"))
  }
  if (grepl("^tutorials/.*-live\\.html$", f)) {
    cells <- xml2::xml_find_all(doc, "//script[starts-with(@type, \"webr-\") and contains(@type, \"-contents\")]")
    exercises <- lapply(xml2::xml_text(cells), function(cell) {
      jsonlite::fromJSON(rawToChar(jsonlite::base64_dec(cell)))$attr$exercise
    })
    stopifnot(length(xml2::xml_find_all(doc, "//script[@type=\"webr-data\"]")) == 1L,
              any(lengths(exercises) > 0L),
              length(xml2::xml_find_all(doc, "//*[contains(@class,\"learnr2-question\")]")) > 0L)
    if (f %in% names(tutorial_data)) {
      stopifnot(file.exists(file.path(dirname(path), tutorial_data[[f]])))
    }
  }
  nodes <- xml2::xml_find_all(doc, "//*[@href or @src or @data-background-image]")
  urls <- unique(c(xml2::xml_attr(nodes, "href"), xml2::xml_attr(nodes, "src"), xml2::xml_attr(nodes, "data-background-image")))
  urls <- urls[!is.na(urls) & nzchar(urls)]
  urls <- urls[!grepl("^(https?:|mailto:|tel:|data:|javascript:|#|//)", urls)]
  for (u in urls) {
    u <- utils::URLdecode(sub("[?#].*$", "", u))
    if (!nzchar(u)) next
    if (startsWith(u, "/physalia-gam-course/")) u <- paste0("/", substring(u, nchar("/physalia-gam-course/") + 1L))
    dest <- if (startsWith(u, "/")) file.path(root_output, substring(u, 2)) else file.path(dirname(path), u)
    if (!file.exists(dest)) failures <- c(failures, paste(f, "->", u))
  }
  if (f %in% deck_pages) {
    source <- sub("\\.html$", ".qmd", f)
    headings <- grep("^## .*\\{#", readLines(source), value = TRUE)
    ids <- sub(".*\\{#([^ .}]+).*", "\\1", headings)
    slides <- xml2::xml_attr(xml2::xml_find_all(doc, "//div[@class=\"slides\"]/section"), "id")
    if (!identical(slides, c("title-slide", ids)))
      failures <- c(failures, paste(f, "has unexpected slide boundaries or order"))
    parse(sub("\\.html$", ".R", file.path(root_output, f)))
  }
  if (length(xml2::xml_find_all(doc, "//script[contains(@src,\"remark\") or contains(@src,\"xaringan\")]")))
    failures <- c(failures, paste(f, "loads a legacy slide runtime"))
}
if (length(failures)) stop("Broken site references:\n", paste(unique(failures), collapse = "\n"))
message("Validated ", length(expected), " HTML pages and ", length(deck_scripts), " R scripts.")
