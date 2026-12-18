PYTHON ?= python3
.PHONY: test install demo

install:
	$(PYTHON) -m pip install .

test:
	$(PYTHON) -m unittest discover -s tests -v

demo:
	$(PYTHON) -m meresv review --units tests/demo/units.tsv --segments tests/demo/segments.tsv --copies tests/demo/copies.tsv -o results/demo
