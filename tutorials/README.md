# Future browser exercises

No interactive extensions are required for the migrated course. Add future
Quarto Live / learnr2 tutorials here and enable extensions per tutorial, not in
website-wide or deck metadata. Register published pages in `_quarto.yml` and link
them from the materials page.

Quarto Live runs webR in the browser and supports static hosting such as GitHub
Pages. learnr2 adds tutorial authoring conveniences on top. At implementation time:

1. Pin and record compatible Quarto Live, webR, and learnr2 versions.
2. Test required R packages against the webR repositories; desktop availability
   does not imply browser availability, especially for compiled packages.
3. Load datasets using browser-accessible URLs or the extension's resource
   mechanism. Desktop `here()` paths are not browser filesystem paths.
4. Start with a small mgcv example and check startup time, reset behaviour,
   solutions, and grading in more than one browser.
5. Retain a static exercise and downloadable R example as an alternative.
6. Check current worker, cross-origin, and asset-loading requirements on the
   deployed GitHub Pages project URL before expanding the tutorial collection.

No Shiny server is assumed, and browser startup may require network access even
when the course itself is hosted statically.

- <https://r-wasm.github.io/quarto-live/>
- <https://github.com/PPBDS/learnr2>
