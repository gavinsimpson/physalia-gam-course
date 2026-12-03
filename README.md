# Generalized Additive Models — Physalia course

Gavin Simpson's course on fitting, checking, interpreting, and extending GAMs in R.

- [Course website](https://gavinsimpson.github.io/physalia-gam-course/)
- [Authoring and publishing](docs/authoring.md)
- [Migration notes and validation](docs/migration.md)
- [Data provenance](docs/data-provenance.md)

All decks and exercises are Quarto documents. Render locally; GitHub Pages serves
the static output. Open `course.Rproj` and follow the
[authoring setup](docs/authoring.md#setup) to install packages into your usual R
library. Then run:

```sh
make site       # website, slide decks, exercises, and solutions
make day-3      # one deck and its R script
make preview   # local preview
make refresh   # recompute everything before teaching
```

Equivalent R entry point: `Rscript scripts/build.R site`.
Course dates are in `_variables.yml`; the programme and preparation instructions
are maintained on the website. See the authoring guide for adding material,
updating dependencies, and explicitly publishing a reviewed release.
