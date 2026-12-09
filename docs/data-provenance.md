# Teaching data

Normal rendering uses local files. Run `Rscript scripts/update-assets.R data`
explicitly to update the temperature snapshot, review the data diff, and run
`make refresh` before publishing.

| Local file | Source | Migration treatment |
|---|---|---|
| `hadcrut4-annual.txt` | Met Office HadCRUT4, version 4.6.0.0, annual Northern Hemisphere series: <https://www.metoffice.gov.uk/hadobs/hadcrut4/data/current/time_series/HadCRUT.4.6.0.0.annual_nh.txt> | Downloaded 2026-09-23; 12 columns, beginning in 1850; original short link was `https://bit.ly/hadcrutv4` |
| `galveston.csv` | Existing repository snapshot, formerly fetched through `https://bit.ly/gam-galveston` | Retained committed data |
| `rats.txt` | Existing repository snapshot, formerly fetched through `https://bit.ly/rat-hormone` | Retained committed data |
| `simulated-gradient.csv` | Existing repository snapshot, formerly fetched through `https://bit.ly/spp-gradient` | Retained committed data |

The untracked temperature CSV in the original checkout was not used.
The course retains the HadCRUT4 teaching example; this is not an update to HadCRUT5.
The upstream `current` path may change, so dataset updates are deliberate rather
than an implicit side effect of rendering.

Initial MD5 checksums (for change detection, not security):

- hadcrut4-annual.txt: `0808581e7b3511b1589dadfdfed8e30b`
- galveston.csv: `7ae81a0a18fc7d1e03b4eb8cac927f9e`
- rats.txt: `f172234e883eb1607001d541da93c223`
- simulated-gradient.csv: `ba52927671869ec2e35f47be78ae7996`

Verification against all four original short URLs on 2026-09-23 confirmed
identical source lines. The temperature link resolves to the Northern Hemisphere
series (`annual_nh.txt`), despite the historic “Global temperature” exercise title.
The migration preserves those original values and labels the hemisphere explicitly.

## Japanese quail growth

`data/quail-growth.csv` contains all 823 rows from the workbook's `growth analysis`
sheet. The extract retains the bird identifier (`eggID`), prenatal treatment
(`group`), sex, days since hatching (`day`), and body mass in grams (`mass`).

Sarraude, T., Hsu, B.-Y., Groothuis, T., & Ruuskanen, S. (2020).
*Dataset of prenatal thyroid hormones manipulation in Japanese quails*.
[Zenodo dataset](https://doi.org/10.5281/zenodo.3741711) ·
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
