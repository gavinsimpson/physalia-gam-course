# Quarto migration record

Starting commit: `97076fdb5c89439febd2de286e721c6705cdb2be` (`main`).
Implementation branch: `codex/quarto-migration` in an isolated worktree.
The original checkout's modified day-one deck and four untracked files were not
incorporated. Baseline rendered files were saved outside the project for review.

The initial migration was tested with R 4.6.1 and Quarto 1.10.18. Package
versions relevant to that validation are recorded below. See
[authoring setup](authoring.md#setup) for the current installation instructions.

## Conversion choices

- Preserve five deck URLs and all exercise HTML basenames.
- Nine R Markdown documents become Quarto; three existing substantive exercises
  join the site. The empty quail placeholder remains unpublished.
- Preserve the teaching order, equations, model specifications, and code examples.
- Use native reveal.js columns, fragments, notes, and overview navigation.
- Make reused code chunks explicit with unique labels and `ref.label`.
- Bundle Fira fonts; use svglite for SVG plots and local data for rendering.
- Replace stale slide dates with session labels. The homepage uses central dates.
- Keep day five and separate solutions public. Interactive tutorials are future work.
- R scripts with teaching placeholders remain hand-written examples, not build
  inputs. In particular, `day-5/brms-gams.R` has intentional incomplete code and
  `day-5/point-process-models.R` has pre-existing invalid punctuation. They are not
  silently rewritten as part of the presentation migration.

## Numerical changes

The temperature example now reads a versioned HadCRUT4 Northern Hemisphere annual snapshot from the
Met Office rather than resolving a mutable short URL at render time. Existing
local snapshots replace remote reads for Galveston Bay, rat hormone, and the
simulated gradient. These data choices are documented in `data-provenance.md`.
Further rendering corrections and validation results are recorded below.

## Validation

Checks performed on 23–24 September 2026:

All published documents completed uncached execution. The final assembled site
passed the link, slide-order, script, and archive checks after the ZIP layout fix.

- Render all five decks and seven exercises/solutions. Check all 16 published
  HTML pages, local links, slide backgrounds, downloads, and slide ID order.
- Exercise the site, slides, day-3, exercises, purl, and persistent preview targets.
- Verify the Pages project-prefix navigation and the feature-branch publishing guard.
- Compare original slide boundaries and incremental pauses with the converted
  sources: 563 body slides plus five title slides; all 42 pauses are fragments.
  Empty legacy notes blocks are omitted; substantive speaker notes are retained.
- Parse all five generated scripts and execute day one from a freshly extracted
  course ZIP. Verify the ZIP has no duplicate paths and retains day/data folders.
- Compare representative numerical results with the original published HTML.
- Check slide navigation and overview in Safari, and responsive website navigation
  at 390 px width in Chromium. Review representative deck layouts against the
  saved baseline and scan all slides for overflow.

The browser checks are sampled visual comparisons plus a complete geometric
overflow scan, not a pixel-by-pixel review of every plot. Package warnings about
fixed-effect uncertainty in marginaleffects and deprecated ggplot2 line `size`
remain visible when running extracted examples; they are not new model changes.

Publishing, changing the Pages source setting, and public-URL smoke testing remain
release steps after source review. No merge or deployment was performed.

All four local datasets were verified line-for-line against the original short
URLs. An initially considered global-temperature snapshot differed and was
replaced before final validation. No change of hemisphere or observations is
included in this migration.

## Execution corrections

- Validate with gratia 0.11.2-23 from upstream commit
  `bc1cf0be026b5169a8539ada018c9c3430ea6c4b`.
- Add multcomp and its dependencies for the existing marginaleffects hypothesis
  tests. They were previously available implicitly in the author's global library.
- Give duplicate chunks in the heart-attack solutions distinct labels, explicitly
  load mgcv/gratia, and use the current `.fitted`, `.lower_ci`, `.upper_ci` column
  names. Model formulas and prediction intervals are unchanged.
- For the initial validation, rebuild glmmTMB 1.1.14 against TMB 1.9.25. The
  available binary was built with TMB 1.9.21.
- Day-one extracted R code executes successfully. Gamma-GLM coefficients,
  negative-binomial coefficients, and the temperature GAM intercept agree with
  the original published values to their displayed rounding precision.
