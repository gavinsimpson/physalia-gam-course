# Authoring the GAM course

## Setup

Install R and the Quarto CLI, then open `course.Rproj`. The authoring packages
are listed in `DESCRIPTION`, including `mgcvUtils` from GitHub. From the project
root, install any missing packages into your usual R library:

```r
cran <- "https://cloud.r-project.org"
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = cran)
}
remotes::install_deps(repos = cran, upgrade = "never")
```

Prefer compatible package binaries on macOS. Packages such as sf and graphics
devices can require system libraries when built from source. If glmmTMB reports
a TMB version mismatch, restart R and reinstall it against the installed TMB
with `install.packages("glmmTMB", type = "source")`.

Participants should follow the website preparation page instead. They do not
need the full authoring environment to run ordinary course examples.

Fira fonts are bundled under `styles/fonts` with their OFL licences. Browsers load
these files locally. The plotting setup registers the fonts with systemfonts if
they are not installed; svglite and ragg can then use them. For other devices or
interactive desktop plots, install the bundled TTFs using Font Book (macOS) or
your operating system's font installer. Regenerate font assets explicitly with
`Rscript scripts/update-assets.R fonts` and review any changes.

## Daily workflow

Run commands from the repository root:

| Make | R equivalent | Purpose |
|---|---|---|
| `make site` | `Rscript scripts/build.R site` | Full local website, downloads, validation |
| `make slides` | `Rscript scripts/build.R slides` | All decks and extracted scripts |
| `make day-3` | `Rscript scripts/build.R day-3` | One deck and its script |
| `make extras` | `Rscript scripts/build.R extras` | Extras deck and its script |
| `make exercises` | `Rscript scripts/build.R exercises` | All published exercises and solutions |
| `make purl` | `Rscript scripts/build.R purl` | Extract and parse deck scripts |
| `make preview` | `Rscript scripts/build.R preview` | Local website preview |
| `make refresh` | `Rscript scripts/build.R refresh` | Full recomputation, bypassing cached results |
| `make check` | `Rscript scripts/build.R check` | Check existing output links and downloads |
| `make publish` | `Rscript scripts/build.R publish` | Local build/check, then publish static output |

In RStudio, render a single deck with
`quarto::quarto_render("day-3/index.qmd", as_job = FALSE)` or use the Render button.
The root Makefile remains the RStudio project build entry point.

R executes with the document's directory as its working directory. Use
`here::here("data", "filename.csv")` for shared datasets and `resources/image.png`
for a figure alongside a deck. Keep the project directories intact and open
`course.Rproj` before running examples.

## Editing and adding material

Edit content in `.qmd` files. Use level-two headings for slides and level-three
headings inside slides. Stable explicit IDs preserve links when titles change.
Use fenced `.columns` / `.column` divs for layouts, `.fragment` for reveals, and
`.notes` for presenter notes. The source editor is useful for complex nested divs.
See `templates/deck.qmd` and `templates/exercise.qmd` for starting points.

Decks opt into `_metadata-slides.yml`; ordinary exercises use the site's HTML
format. Edit shared colours/fonts in `styles/_tokens.scss`, deck-specific rules
in `styles/slides.scss`, and website rules in `styles/website.scss`.

Add every new published page to `project.render` in `_quarto.yml` and link it from
the corresponding day’s materials page. The quail placeholder and templates are
deliberately excluded.
Update `_variables.yml` for the next course dates. Keep the homepage programme and
participant preparation instructions current. README is an authoring entry point;
the website is the source of truth for course information.

Chunk labels must be unique within a document. To show code without running it,
use `eval=FALSE`, then refer to that code in a later chunk using `ref.label`.
The first executing reference must have `purl=TRUE` so it appears in the extracted
script; subsequent display-only repetitions should use `purl=FALSE` to avoid
repeated execution. Check the extracted script whenever rearranging code chunks.

## Reproducibility

Local `freeze: auto` speeds whole-site renders. Rendering one document executes
that document, although knitr may reuse its chunk cache. Data, shared code, and
package changes are not reliably detected by freeze. Run `make refresh` after
those changes and before each course. It clears the local freezer and requests
fresh chunk computation. Neither caches nor rendered HTML belong in the source
branch.

Keep random seeds explicit in stochastic examples. Do not silently update model
specifications to make a render pass. Record any statistical changes in
`docs/migration.md` or a later change note. Use `scripts/update-assets.R data`
only when deliberately updating the temperature snapshot; see data provenance.
Animations can take several minutes to regenerate.

After updating packages, run `make refresh` and review the outputs. Record
package versions with `sessionInfo()` when documenting a build or reporting an issue.

## Publishing and rollback

Review and merge source changes first. Before rendering, `make publish` checks
that the daily slide scripts and `extras/extras.R` are committed and match a fresh extraction
from their decks. It leaves the scripts untouched. If the check fails, run
`make purl`, review the changes and commit the updated scripts.

From a clean `main` checkout, `make publish` builds the complete site locally,
checks it, and invokes
`quarto publish gh-pages --no-render --no-browser`. GitHub does not execute R or
Quarto. Configure Settings → Pages to deploy from the root of `gh-pages` and ensure
the published output contains `.nojekyll`. Preserve the existing project URL.

Before the first migration deployment, record the currently deployed commit and
Pages source setting. Keep the previous static deployment until the new site has
passed a public-link smoke test. To roll back, restore that output on `gh-pages`
(or restore the former Pages source setting if the first deployment failed).
The feature branch deliberately cannot publish through the build wrapper.

Check the homepage, each deck URL, an exercise, a solution, and the
[GitHub ZIP](https://github.com/gavinsimpson/physalia-gam-course/archive/refs/heads/main.zip)
after deployment. GitHub builds the ZIP from the files pushed to `main`.
The ZIP includes all slide scripts. Each is also available on the course site.
Historical remark numeric slide fragments may differ; new
links should use explicit reveal.js slide IDs. Netlify and custom domains are
optional later changes, not dependencies of this workflow.

## Extracted scripts

Edit the slide code in `day-N/index.qmd` or `extras/extras.qmd`. Run `make purl`
to regenerate all scripts, or use the deck's build target (for example,
`make day-3` or `make extras`). Review and commit each updated R script alongside
its slides so GitHub's ZIP stays current.

From the course root, run a generated script with, for example,
`source("day-1/index.R", chdir = TRUE)`. This preserves the deck-relative paths
used for images. Code referenced by `ref.label` is expanded in memory before
`knitr::purl()` runs; the `.qmd` remains the only editable source.

The terminal preview target prints its local URL; open that URL and stop the
server with Ctrl+C. It invokes the Quarto CLI through R's `system2()` so the
server remains attached to the terminal. The R package's interactive
`quarto::quarto_preview()` starts a background process that ends when a short-lived
`Rscript` session exits, so it is better suited to an open RStudio/R session.
