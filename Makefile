PYTHON ?= python

.PHONY: lint test clean build package-check

lint:
	$(PYTHON) -m ruff check .

test:
	$(PYTHON) -m pytest -q

clean:
	rm -rf build dist .sdist-check mtasemotif.egg-info

build: clean
	$(PYTHON) -m build

package-check: build
	$(PYTHON) -m twine check dist/*
	$(PYTHON) -m pytest -q tests/test_no_rebase_bundling.py tests/test_packaging_release.py
