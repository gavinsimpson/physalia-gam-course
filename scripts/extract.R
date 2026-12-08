deck_script <- function(input) sub("\\.qmd$", ".R", input)

# knitr::purl() does not expand ref.label when tangling. Expand only explicit
# references in a temporary in-memory copy, leaving the authoring source intact.
extract_deck <- function(input, output = deck_script(input)) {
  lines <- readLines(input, warn = FALSE)
  blocks <- list(); definitions <- list(); i <- 1L
  while (i <= length(lines)) {
    if (!grepl("^```\\{r([ ,}]|$)", lines[i])) { i <- i + 1L; next }
    ends <- which(lines[seq.int(i + 1L, length(lines))] == "```")
    if (!length(ends)) stop("Unclosed chunk in ", input)
    end <- i + ends[1]
    body <- if (end > i + 1L) lines[seq.int(i + 1L, end - 1L)] else character()
    header <- lines[i]
    inside <- sub("^```\\{r[ ,]*", "", header)
    name <- strsplit(inside, "[, }]")[[1]][1]
    if (grepl("^[[:alnum:]_.-]+$", name) && !grepl("^[^,}]*=", inside)) definitions[[name]] <- body
    blocks[[length(blocks) + 1L]] <- list(start = i, end = end, header = header, body = body)
    i <- end + 1L
  }
  for (b in rev(blocks)) {
    if (!grepl("ref.label=", b$header, fixed = TRUE)) next
    reference <- sub(".*ref.label=\"([^\"]+)\".*", "\\1", b$header)
    if (identical(reference, b$header) || is.null(definitions[[reference]]))
      stop("Unresolved ref.label in ", input, ": ", b$header)
    lines <- c(head(lines, b$start), definitions[[reference]], b$body,
               lines[seq.int(b$end, length(lines))])
  }
  knitr::knit_code$restore()
  knitr::purl(text = lines, output = output, documentation = 1, quiet = TRUE)
  # Keep the tracked scripts free of trailing spaces and knitr's final blank line.
  code <- trimws(readLines(output), which = "right")
  if (length(code) && !nzchar(tail(code, 1L))) code <- head(code, -1L)
  writeLines(c("# Generated from", paste0("# ", input),
               paste0("# Run from the course root: source(\"", deck_script(input), "\", chdir = TRUE)"),
               "# Keep the course folders together so data and assets resolve.", "", code), output)
  parse(output)
  invisible(output)
}
