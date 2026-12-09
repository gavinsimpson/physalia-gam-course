# Browser exercises

The [Day 1 materials page](../day-1/materials.qmd) links to the
[AIDS cases in Belgium](belgium-aids-live.qmd) and
[global temperature](global-temperature-live.qmd) walkthroughs. The
[Day 2 materials page](../day-2/materials.qmd) links to the
[milk-yield](milk-yield-live.qmd) and [South Pole CO₂](south-pole-co2-live.qmd)
walkthroughs. The [Day 3 materials page](../day-3/materials.qmd) links to the
[Los Angeles ozone](ozone-live.qmd) and [quail growth](quail-growth-live.qmd)
walkthroughs. The [Day 4 materials page](../day-4/materials.qmd)
links to the [Balruddery soil moisture](soil-moisture-live.qmd) and
[hierarchical GAMs for quail growth](quail-hgam-live.qmd) walkthroughs.
Each uses Quarto Live and learnr2
to run R in the browser, give feedback and save answers. The materials pages
also link to the RStudio exercises.

Render an individual walkthrough from the course root, for example with
`quarto render tutorials/milk-yield-live.qmd`.
Both `make exercises` and `make site` include the walkthroughs. Authors need
learnr2 (tested with CRAN 0.1.3). The vendored Quarto Live extension, version
0.1.3-dev, uses webR 0.6.0. Its format and knitr include apply only to the walkthroughs.

Serve the rendered site over HTTP(S) to run the exercises. At startup, the browser
downloads webR and its R packages. The Belgium walkthrough reads the shared
course file `data/belgium-aids.csv`. Its `webr.repos` entry supplies the
`gap` dependency for DHARMa's simulated residuals. The temperature walkthrough loads
`resources/hadcrut4-nh-annual.csv` into the webR filesystem. Keep that CSV beside
the page in its `resources` directory. The year and temperature columns match the
course's Northern Hemisphere snapshot in `data/hadcrut4-annual.txt`.
The milk-yield walkthrough includes the 35 weekly observations directly in R
code, as in the [original exercise](../day-2/milk-yield.qmd).
The South Pole and ozone walkthroughs use `webr.resources` to load
`../data/south_pole.csv` and `../data/ozone.csv` from the shared course data.
Both quail walkthroughs load `../data/quail-growth.csv` the same way.
The soil moisture walkthrough loads `balruddery_2019` directly from **naboer**.
Its `webr.repos` entry supplies the WebAssembly build from Gavin's R-universe.
