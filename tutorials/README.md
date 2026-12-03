# Browser exercises

The [global temperature walkthrough](global-temperature-live.qmd) uses Quarto Live
and learnr2 to run R in the browser, give feedback and save answers. The Day 2
materials page also links to the static exercise and the R script.

Render from the course root with `quarto render tutorials/global-temperature-live.qmd`.
Both `make exercises` and `make site` include the walkthrough. Authors need
learnr2 (tested with CRAN 0.1.3). The vendored Quarto Live extension, version
0.1.3-dev, uses webR 0.6.0. Its format and knitr include apply only to this page.

Serve the rendered site over HTTP(S) to run the exercises. At startup, the browser
downloads webR and its R packages, then loads `resources/hadcrut4-nh-annual.csv`
into the webR filesystem. Keep that CSV beside the page in its `resources`
directory. The year and temperature columns match the course's Northern Hemisphere
snapshot in `data/hadcrut4-annual.txt`.
