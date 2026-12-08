# Validate the static output. No network requests are needed.
stopifnot(dir.exists("_site"))
root_output <- normalizePath("_site")
expected <- sub("\\.qmd$", ".html", yaml::read_yaml("_quarto.yml")$project$render)
required <- c(expected, sprintf("day-%d/index.R", 1:5), "downloads/gam-course.zip")
missing <- required[!file.exists(file.path(root_output, required))]
if (length(missing)) stop("Missing output: ", paste(missing, collapse = ", "))
archive <- utils::unzip(file.path(root_output, "downloads/gam-course.zip"), list = TRUE)$Name
bundle_files <- c(yaml::read_yaml("_quarto.yml")$project$render,
                  sprintf("day-%d/index.R", 1:5), "course.Rproj", "data/hadcrut4-annual.txt",
                  "styles/fonts/FiraSans-Regular.ttf", "scripts/plot-setup.R",
                  "data/belgium-aids.csv", "tutorials/resources/hadcrut4-nh-annual.csv",
                  "data/south_pole.csv", "data/ozone.csv",
                  "tutorials/_metadata.yml",
                  "tutorials/_extensions/r-wasm/live/_extension.yml",
                  "tutorials/_extensions/r-wasm/live/_knitr.qmd")
stopifnot(!anyDuplicated(archive), all(bundle_files %in% archive))
failures <- character()
tutorial_data <- c("tutorials/belgium-aids-live.html" = "../data/belgium-aids.csv",
                   "tutorials/global-temperature-live.html" = "resources/hadcrut4-nh-annual.csv",
                   "tutorials/south-pole-co2-live.html" = "../data/south_pole.csv",
                   "tutorials/ozone-live.html" = "../data/ozone.csv")
for (f in expected) {
  path <- file.path(root_output, f)
  doc <- xml2::read_html(path)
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
  if (grepl("^day-[1-5]/index.html$", f)) {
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
message("Validated ", length(expected), " HTML pages, five R scripts, and the course bundle.")
