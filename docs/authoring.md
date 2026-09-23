# Authoring the GAM course

## Setup

Install R and the Quarto CLI, open `course.Rproj`, and restore the authoring
packages with `Rscript scripts/restore.R` from a terminal (or `source("scripts/restore.R")` in R). The tested R and Quarto versions are recorded in
`docs/migration.md`; package versions and repository/commit provenance are in
`renv.lock`. Install system libraries needed by sf and graphics devices before
restoring from source. On macOS, prefer compatible package binaries.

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
| `make slides` | `Rscript scripts/build.R slides` | All five decks and extracted scripts |
| `make day-3` | `Rscript scripts/build.R day-3` | One deck and its script |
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
for a figure alongside a deck. Keep the downloaded course bundle's directories
intact, and open its R project before running examples.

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
the materials page. The quail placeholder and templates are deliberately excluded.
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

After intentionally updating packages, run `make refresh`, review outputs, then
`Rscript scripts/lock-environment.R`. This captures development package provenance
as well as versions. Never use a blanket package update as part of rendering.

## Publishing and rollback

Review and merge source changes first. From a clean `main` checkout, `make publish`
builds the complete site locally, checks it, and invokes
`quarto publish gh-pages --no-render --no-browser`. GitHub does not execute R or
Quarto. Configure Settings → Pages to deploy from the root of `gh-pages` and ensure
the published output contains `.nojekyll`. Preserve the existing project URL.

Before the first migration deployment, record the currently deployed commit and
Pages source setting. Keep the previous static deployment until the new site has
passed a public-link smoke test. To roll back, restore that output on `gh-pages`
(or restore the former Pages source setting if the first deployment failed).
The feature branch deliberately cannot publish through the build wrapper.

Check the homepage, all five deck URLs, an exercise, a solution, and the course ZIP
after deployment. Historical remark numeric slide fragments may differ; new
links should use explicit reveal.js slide IDs. Netlify and custom domains are
optional later changes, not dependencies of this workflow.

## Extracted scripts

From the course root, run a generated script with, for example,
`source("day-1/index.R", chdir = TRUE)`. This preserves the deck-relative paths
used for images. Code referenced by `ref.label` is expanded in memory before
`knitr::purl()` runs; the `.qmd` remains the only editable source.

For the recommended complete restore, run `Rscript scripts/restore.R`. It calls
`renv::restore()` and checks whether the restored glmmTMB binary matches TMB. If
necessary it rebuilds glmmTMB from source without changing the pinned versions.
This needs the usual R C++ toolchain (Xcode command-line tools on macOS, Rtools on
Windows). The global R library is not modified.

The terminal preview target prints its local URL; open that URL and stop the
server with Ctrl+C. It invokes the Quarto CLI through R's `system2()` so the
server remains attached to the terminal. The R package's interactive
`quarto::quarto_preview()` starts a background process that ends when a short-lived
`Rscript` session exits, so it is better suited to an open RStudio/R session.
