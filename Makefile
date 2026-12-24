PYTHON ?= python3
.PHONY: test install demo

install:
	$(PYTHON) -m pip install .

test:
	$(PYTHON) -m unittest discover -s tests -v

demo:
	$(PYTHON) -m merossv tests/demo -o results/review.tsv --summary results/summary.json --force
