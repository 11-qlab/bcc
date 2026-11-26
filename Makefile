PY ?= python3

.PHONY: help table demo rabi dephasing screen qe-inputs qe-check test lint clean

help:
	@echo "make table  - frequency frontier table"
	@echo "make demo   - Stage 1 driven-oscillator experiment"
	@echo "make rabi   - Stage 1b Rabi flopping in an anharmonic trap"
	@echo "make dephasing - Stage 1c coherence-time requirement"
	@echo "make screen - Stage 2 material screening vs CMOS"
	@echo "make qe-inputs - write Quantum ESPRESSO inputs"
	@echo "make qe-check  - verify pw.x and pseudopotentials"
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

rabi:
	$(PY) scripts/stage1b_rabi.py

dephasing:
	$(PY) scripts/stage1c_dephasing.py

screen:
	$(PY) scripts/stage2_screen.py

qe-inputs:
	$(PY) scripts/qe_inputs.py

qe-check:
	@rc=0; $(PY) scripts/run_qe.py si --check || rc=1; $(PY) scripts/run_qe.py mos2 --check || rc=1; exit $$rc
