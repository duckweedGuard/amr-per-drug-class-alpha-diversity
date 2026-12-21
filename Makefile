PY ?= python

.PHONY: setup download download-rrna inspect run run-rrna test all clean

setup:
	$(PY) -m pip install -r requirements.txt

download:
	$(PY) -m src.download

download-rrna:
	$(PY) -m src.download --with-rrna

inspect:
	$(PY) -m src.inspect_data

run:
	$(PY) -m src.main

run-rrna:
	$(PY) -m src.main --taxonomy-source rrna --skip-inspect

test:
	$(PY) -m pytest -q tests

all: download inspect test run

clean:
	rm -rf results/*.csv results/*.txt results/*.json results/summary.md results/figures/*.png data/processed/*
