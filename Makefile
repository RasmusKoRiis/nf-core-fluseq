SHELL := /bin/bash
.SHELLFLAGS := -eo pipefail -c
PYTHON ?= python3
BLACK_VERSION := 25.1.0
PRETTIER := npx --yes prettier@3.6.2
WRAPPER_REV := 747eac46e353f9576485fcb8c4d7b89673645952
ADAPTER := fluseq/master_csv/bin/report_schema.py

export NXF_SYNTAX_PARSER := v1
export NXF_ANSI_LOG := false

.PHONY: check lint black prettier shell test smoke nf-test check-wrapper format

check: lint check-wrapper test smoke nf-test

lint: black prettier shell

black:
	git ls-files -z -- 'bin/*.py' 'tests/*.py' | xargs -0 $(PYTHON) -m black --required-version $(BLACK_VERSION) --check

# Only tracked files belong to the CI checks. Leave private drafts alone.
prettier:
	git ls-files -z | xargs -0 $(PRETTIER) --check --ignore-unknown

shell:
	git ls-files -z -- '*.sh' | xargs -0 -n 1 bash -n

format:
	git ls-files -z -- 'bin/*.py' 'tests/*.py' | xargs -0 $(PYTHON) -m black --required-version $(BLACK_VERSION)
	git ls-files -z | xargs -0 $(PRETTIER) --write --ignore-unknown

test:
	nextflow -version
	$(PYTHON) -m pytest -p no:cacheprovider --fail-on-skip -rs

smoke:
	nextflow config . -profile docker,server
	nextflow run . --help
	cd tests/input_check && nextflow -C nextflow.config run main.nf --input ../data/input_check/routine.csv --samples_dir ../data/input_check/fastq
	cd tests/input_check && nextflow -C nextflow.config run main.nf --input ../data/input_check/explicit.csv
	cd tests/reference_provenance && nextflow -C nextflow.config run main.nf --references ../data/surveillance_summary

nf-test:
	nf-test test tests/modules/local/surveillance_summary.nf.test modules/local/cat_fastq/tests/main.nf.test

# Compare bytes only. Never run downloaded wrapper code in the pipeline checkout.
check-wrapper:
ifdef WRAPPER_ROOT
	cmp bin/report_schema.py "$(WRAPPER_ROOT)/$(ADAPTER)"
else
	curl -fsSL --retry 3 --max-time 30 "https://raw.githubusercontent.com/folkehelseinstituttet/ngs_scripts/$(WRAPPER_REV)/$(ADAPTER)" | cmp bin/report_schema.py -
endif

.PHONY: install-black
install-black:
	$(PYTHON) -m pip install black==$(BLACK_VERSION)
