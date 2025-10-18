PYTHON ?= python3

.PHONY: install install-dev lint format format-check test coverage notebooks clean

install:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -e .

install-dev:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -e ".[dev]"

lint:
	ruff check src tests

format:
	black src tests

format-check:
	black --check src tests

test:
	pytest

coverage:
	pytest --cov=src --cov-report=xml

notebooks:
	$(PYTHON) -m pip install -e ".[notebooks]"

clean:
	rm -rf build dist .pytest_cache .mypy_cache .ruff_cache *.egg-info coverage.xml .coverage
