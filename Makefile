.PHONY: clean data lint requirements sync_data_to_s3 sync_data_from_s3 page page-sync \
page-run page-stage docs docs-sync docs-render test test-download install_package \
install_develop

#################################################################################
# GLOBALS                                                                       #
#################################################################################

PROJECT_DIR := $(shell dirname $(realpath $(lastword $(MAKEFILE_LIST))))
BUCKET = [OPTIONAL] your-bucket-for-syncing-data (do not include 's3://')
PROFILE = default
PYTHON_INTERPRETER = python
#################################################################################
# COMMANDS                                                                      #
#################################################################################

## Install Python Dependencies
requirements:
	$(PYTHON_INTERPRETER) -m pip install -U pip setuptools wheel
	$(PYTHON_INTERPRETER) -m pip install -r requirements.txt

## Install the msgmascsgeo package into the current environment (pip install .)
install_package:
	$(PYTHON_INTERPRETER) -m pip install .

## Install msgmascsgeo as editable, for working on the package itself
install_develop:
	$(PYTHON_INTERPRETER) -m pip install --editable .

## Delete all compiled Python files
clean:
	find . -type f -name "*.py[co]" -delete
	find . -type d -name "__pycache__" -delete

## Lint using flake8
lint:
	flake8 src

## Build the whole project site: sync + execute the example notebooks, then the Quarto site
## (landing page, the two channel pages, the CLI page and the API reference) into docs/.
## Run it where the ESA DSK terrain model lives to include the DTM result; without the DSK
## the notebooks run the ellipsoid reproduction only and say so on their pages.
## Requires jupytext + nbconvert (the conda env used for the notebooks).
page: page-sync page-run docs
	@echo "GitHub Pages: Settings > Pages > Source 'Deploy from a branch' > /docs (branch develop or main)"

## Run the kernel-free test suite (Tier 1: no SPICE kernels, no data volume,
## no network). The download tests are excluded; run them with test-download.
test:
	$(PYTHON_INTERPRETER) -m pytest tests/ -q -m "not download"

## Download tests, on top of `make test`: the ADR-008 download() path against a
## minimal local HTTP mirror, plus one real fetch of the three text kernels
## (LSK, PCK, SCLK, a few hundred KB) from the NASA archive. Needs network.
test-download: test
	$(PYTHON_INTERPRETER) -m pytest tests/test_kernels_download.py -m download

## Build the Quarto site: the landing page (index.qmd), the two channel pages, the CLI page,
## the executed example notebooks and the quartodoc API reference. Needs quarto + quartodoc;
## never executes a notebook, so the site re-renders from committed notebooks and committed
## figures without kernels (ADR-013).
docs: docs-render
	@echo "wrote docs/ ($$(du -sh docs | cut -f1))"

## Regenerate the API reference from the msgmascsgeo docstrings.
docs-sync:
	$(PYTHON_INTERPRETER) -m quartodoc build

## Copy the executed notebooks into worked_examples/ for the site to render.
## Why this exists: Quarto silently DROPS an .ipynb from a project render when a same-stem
## .py sits beside it (it assumes the .py is the source and the notebook its build product),
## and it does not render the .py either — so notebooks/SPICE_MASCS_*.{py,ipynb} paired by
## jupytext would just vanish from the site, links and all, with rc=0. The staged copies
## break the pairing. Copy only: nothing is executed here (ADR-013).
page-stage:
	@mkdir -p worked_examples
	@for nb in SPICE_MASCS_VIRS SPICE_MASCS_UVVS; do \
	    if [ -f notebooks/$$nb.ipynb ]; then cp -p notebooks/$$nb.ipynb worked_examples/$$nb.ipynb; \
	    else echo "MISSING notebooks/$$nb.ipynb — run 'make page-sync page-run' first"; exit 1; fi; \
	done
	@echo "staged worked_examples/SPICE_MASCS_{VIRS,UVVS}.ipynb"

## Render the Quarto site into docs/ (index.html, virs.html, uvvs.html, cli.html,
## worked_examples/, reference/, search.json, site_libs/).
## No leading dash: a failed render used to be swallowed and left a wiped docs/ behind.
## QUARTO_SHARE_PATH: the conda-forge launcher resolves its share tree one level too
## high ($(PREFIX)/share instead of $(PREFIX)/share/quarto), which breaks the pandoc
## lua filters ("module 'readqmd' not found") and wipes docs/ on the way out. Set it
## only for that layout; a correctly packaged quarto is unaffected.
docs-render: page-stage
	$(PYTHON_INTERPRETER) -m quartodoc build >/dev/null
	@qsp="$$(readlink -f "$$(command -v quarto)")"; root="$$(dirname "$$(dirname "$$qsp")")"; \
	  if [ ! -f "$$root/share/version" ] && [ -f "$$root/share/quarto/version" ]; then \
	    export QUARTO_SHARE_PATH="$$root/share/quarto"; \
	  fi; \
	  quarto render
	@touch docs/.nojekyll

## The notebooks' .py files are the source, the .ipynb their build product: convert with
## jupytext. No execution, so it needs neither kernels nor data.
page-sync:
	$(PYTHON_INTERPRETER) -m jupytext --to ipynb --sync \
		notebooks/SPICE_MASCS_VIRS.py notebooks/SPICE_MASCS_UVVS.py

## Execute the example notebooks in place, capturing outputs into the .ipynb.
## Needs the PDS granules and the SPICE kernels; add MASCS_DSK=/path/to/mercury_m005.bds to
## the environment to run the DTM comparison too.
page-run:
	$(PYTHON_INTERPRETER) -m jupyter nbconvert --to notebook --execute --inplace \
		notebooks/SPICE_MASCS_VIRS.ipynb
	$(PYTHON_INTERPRETER) -m jupyter nbconvert --to notebook --execute --inplace \
		notebooks/SPICE_MASCS_UVVS.ipynb

#################################################################################
# PROJECT RULES                                                                 #
#################################################################################



#################################################################################
# Self Documenting Commands                                                     #
#################################################################################

.DEFAULT_GOAL := help

# Inspired by <http://marmelab.com/blog/2016/02/29/auto-documented-makefile.html>
# sed script explained:
# /^##/:
# 	* save line in hold space
# 	* purge line
# 	* Loop:
# 		* append newline + line to hold space
# 		* go to next line
# 		* if line starts with doc comment, strip comment character off and loop
# 	* remove target prerequisites
# 	* append hold space (+ newline) to line
# 	* replace newline plus comments by `---`
# 	* print line
# Separate expressions are necessary because labels cannot be delimited by
# semicolon; see <http://stackoverflow.com/a/11799865/1968>
.PHONY: help
help:
	@echo "$$(tput bold)Available rules:$$(tput sgr0)"
	@echo
	@sed -n -e "/^## / { \
		h; \
		s/.*//; \
		:doc" \
		-e "H; \
		n; \
		s/^## //; \
		t doc" \
		-e "s/:.*//; \
		G; \
		s/\\n## /---/; \
		s/\\n/ /g; \
		p; \
	}" ${MAKEFILE_LIST} \
	| LC_ALL='C' sort --ignore-case \
	| awk -F '---' \
		-v ncol=$$(tput cols) \
		-v indent=19 \
		-v col_on="$$(tput setaf 6)" \
		-v col_off="$$(tput sgr0)" \
	'{ \
		printf "%s%*s%s ", col_on, -indent, $$1, col_off; \
		n = split($$2, words, " "); \
		line_length = ncol - indent; \
		for (i = 1; i <= n; i++) { \
			line_length -= length(words[i]) + 1; \
			if (line_length <= 0) { \
				line_length = ncol - indent - length(words[i]) - 1; \
				printf "\n%*s ", -indent, " "; \
			} \
			printf "%s ", words[i]; \
		} \
		printf "\n"; \
	}' \
	| more $(shell test $(shell uname) = Darwin && echo '--no-init --raw-control-chars')
