PYTHON ?= python3
.PHONY: test install demo

install:
	$(PYTHON) -m pip install .

test:
	$(PYTHON) -m unittest discover -s tests -v

demo:
	$(PYTHON) -m meresv tests/demo -o results/review.tsv
