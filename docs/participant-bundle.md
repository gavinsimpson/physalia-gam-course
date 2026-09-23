# GAM course materials

Extract the complete ZIP and open `course.Rproj`. Keep the day, data, scripts,
styles, and resources directories together.

Follow the [course preparation instructions](https://gavinsimpson.github.io/physalia-gam-course/preparation.html)
to install participant packages. The download does not activate the full authoring
`renv` environment automatically.

The `day-N/index.R` files contain code extracted from each deck. From the project
root, run a script with `source("day-1/index.R", chdir = TRUE)`, or work through its
examples interactively. Shared datasets are found with `here::here("data", ...)`.

Exercises and editable deck sources are `.qmd` files. Rendered decks, exercises,
and public solutions are available on the [course website](https://gavinsimpson.github.io/physalia-gam-course/).
Rendering sources yourself also requires Quarto and the relevant R packages.

To maintain or rebuild the complete website, use the
[source repository](https://github.com/gavinsimpson/physalia-gam-course) and its
`docs/authoring.md` guide. The lockfile records the full authoring environment;
it is separate from the smaller participant installation.
