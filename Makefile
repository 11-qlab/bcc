PY ?= python3

.PHONY: help table demo test lint clean

help:
	@echo "make table  - frequency frontier table"
	@echo "make demo   - Stage 1 driven-oscillator experiment"
	@echo "make test   - run pytest"
	@echo "make clean  - remove generated results"

table:
	$(PY) scripts/frequency_table.py

demo:
	$(PY) scripts/stage1_tdse_demo.py

test:
	$(PY) -m pytest tests -q

clean:
	rm -rf results/*.json .pytest_cache
