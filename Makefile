.DEFAULT_GOAL := site
.PHONY: site all slides exercises purl preview refresh publish check day-1 day-2 day-3 day-4 day-5 extras
all: site
site slides exercises purl preview refresh publish check day-1 day-2 day-3 day-4 day-5 extras:
	Rscript scripts/build.R $@
