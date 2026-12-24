.DEFAULT_GOAL := help
.PHONY: help setup experiments figures report summary all test lint format typecheck ci

help: ## Show this list
	@awk 'BEGIN {FS = ":.*## "} /^[a-z-]+:.*## / {printf "  %-12s %s\n", $$1, $$2}' $(MAKEFILE_LIST)

setup: ## Install the locked dependencies
	uv sync --locked

experiments: ## Run every experiment (fourteen optimisations; about a quarter of an hour on 15 cores)
	uv run wing-mdo experiments

figures: ## Draw the figures of the README from results/
	uv run wing-mdo figures

report: ## Write the tables of results/ into the README
	uv run wing-mdo report

summary: ## Print the reference and the optimised designs
	uv run wing-mdo summary

all: experiments figures report ## Everything, from the models to the README

test: ## Run the tests
	uv run pytest

lint: ## Lint and check the formatting
	uv run ruff check .
	uv run ruff format --check .

format: ## Fix what the linter can fix and reformat
	uv run ruff check --fix .
	uv run ruff format .

typecheck: ## Check the types
	uv run mypy

ci: lint typecheck test ## Everything the CI runs
	uv run wing-mdo report --check
