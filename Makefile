.PHONY: clean data lint requirements sync_data_to_s3 sync_data_from_s3 page page-sync \
page-run page-html docs docs-sync docs-render test test-download

#################################################################################
# GLOBALS                                                                       #
#################################################################################

PROJECT_DIR := $(shell dirname $(realpath $(lastword $(MAKEFILE_LIST))))
BUCKET = [OPTIONAL] your-bucket-for-syncing-data (do not include 's3://')
PROFILE = default
PROJECT_NAME = messenger-mercury-surface-cassification-unsupervised_dlr
PYTHON_INTERPRETER = python

ifeq (,$(shell which conda))
HAS_CONDA=False
else
HAS_CONDA=True
endif

CONDA_INTERPRETER:=$(shell type -p mamba || echo conda)
#################################################################################
# COMMANDS                                                                      #
#################################################################################

## Install Python Dependencies
requirements: test_environment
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

## Set up python interpreter environment
create_environment:
ifeq (True,$(HAS_CONDA))
	@echo ">>> Detected $(CONDA_INTERPRETER), creating conda environment."
	$(CONDA_INTERPRETER) create --name $(PROJECT_NAME) --file requirements.txt python=3
	@echo ">>> New conda env created. Activate with:\nsource activate $(PROJECT_NAME)"
else
	$(PYTHON_INTERPRETER) -m pip install -q virtualenv virtualenvwrapper
	@echo ">>> Installing virtualenvwrapper if not already installed.\nMake sure the following lines are in shell startup file\n\
	export WORKON_HOME=$$HOME/.virtualenvs\nexport PROJECT_HOME=$$HOME/Devel\nsource /usr/local/bin/virtualenvwrapper.sh\n"
	@bash -c "source `which virtualenvwrapper.sh`;mkvirtualenv $(PROJECT_NAME) --python=$(PYTHON_INTERPRETER)"
	@echo ">>> New virtualenv created. Activate with:\nworkon $(PROJECT_NAME)"
endif

## Test python environment is setup correctly
test_environment:
	$(PYTHON_INTERPRETER) test_environment.py

## Build the whole project page: jupytext -> execute -> docs/index.html, then the
## Quarto site (API + CLI pages) around it.
## Run it where the ESA DSK terrain model lives to include the DTM result; without the DSK
## the notebook runs the ellipsoid reproduction only and says so on the page.
## Requires jupytext + nbconvert (the conda env used for the notebooks).
page: page-sync page-run page-html docs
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

## Build the Quarto site: the landing page from the executed notebook plus the
## quartodoc API reference. Needs quarto + quartodoc; never executes the
## notebook, so the page re-renders from a committed notebook without kernels
## (ADR-013).
docs: page-html docs-render
	@echo "wrote docs/ ($$(du -sh docs | cut -f1))"

## Regenerate the API reference from the msgmascsgeo docstrings.
docs-sync:
	$(PYTHON_INTERPRETER) -m quartodoc build

## Render the Quarto site into docs/ (index.html, cli.html, reference/,
## search.json, site_libs/). index.ipynb must be staged first (page-html).
docs-render:
	$(PYTHON_INTERPRETER) -m quartodoc build >/dev/null
	-quarto render
	@touch docs/.nojekyll

## notebooks/SPICE_MASCS.py is the source, the .ipynb its build product: convert with jupytext.
## No execution, so it needs neither kernels nor data.
page-sync:
	$(PYTHON_INTERPRETER) -m jupytext --to ipynb --output notebooks/SPICE_MASCS.ipynb notebooks/SPICE_MASCS.py

## Execute the example notebook in place, capturing outputs into the .ipynb.
## Needs the PDS granule and the SPICE kernels; add MASCS_DSK=/path/to/mercury_m005.bds to
## the environment to run the DTM comparison too.
page-run:
	$(PYTHON_INTERPRETER) -m jupyter nbconvert --to notebook --execute --inplace notebooks/SPICE_MASCS.ipynb

## Stage the executed notebook as index.ipynb at the repo root (gitignored), the
## Quarto site's source for the landing page (ADR-013). Does not execute, so the
## page can be refreshed from a committed notebook anywhere; Quarto renders it
## with code-fold instead of the old nbconvert collapsible template.
page-html:
	@cp notebooks/SPICE_MASCS.ipynb index.ipynb
	@echo "staged index.ipynb ($$(du -h index.ipynb | cut -f1))"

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
