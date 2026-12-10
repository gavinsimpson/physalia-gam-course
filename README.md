# Generalized Additive Models — Physalia course

Gavin Simpson's course on fitting, checking, interpreting, and extending GAMs in R.

## Course participants

Follow the [setup instructions](https://gavinsimpson.github.io/physalia-gam-course/preparation.html),
then [download the course materials from GitHub (ZIP)](https://github.com/gavinsimpson/physalia-gam-course/archive/refs/heads/main.zip).
Extract the ZIP and open `course.Rproj` in RStudio. Keep the folders together
so the examples can find the data and figures.

The ZIP includes the Quarto slides, exercises and R code for all five days.
Open `index.R` in the day's folder to follow along with the slides.
You can also download individual scripts here.

[Day 1](https://gavinsimpson.github.io/physalia-gam-course/day-1/index.R) ·
[Day 2](https://gavinsimpson.github.io/physalia-gam-course/day-2/index.R) ·
[Day 3](https://gavinsimpson.github.io/physalia-gam-course/day-3/index.R) ·
[Day 4](https://gavinsimpson.github.io/physalia-gam-course/day-4/index.R) ·
[Day 5](https://gavinsimpson.github.io/physalia-gam-course/day-5/index.R) ·
[Extras](https://gavinsimpson.github.io/physalia-gam-course/extras/extras.R)

## Authoring the course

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
make extras     # the Extras deck and its R script
make preview   # local preview
make refresh   # recompute everything before teaching
```

Equivalent R entry point: `Rscript scripts/build.R site`.
Course dates are in `_variables.yml`; the programme and preparation instructions
are maintained on the website. See the authoring guide for adding material,
updating dependencies, and explicitly publishing a reviewed release.
