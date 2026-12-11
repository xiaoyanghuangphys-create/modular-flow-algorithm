PYTHON ?= python3
export OPENBLAS_NUM_THREADS = 1
export VECLIB_MAXIMUM_THREADS = 1
export MKL_NUM_THREADS = 1
export OMP_NUM_THREADS = 1

.PHONY: smoke benchmark figures validate reproduce

smoke:
	$(PYTHON) -m unittest discover -s tests -v

benchmark:
	$(PYTHON) scripts/cmi_integral.py
	$(PYTHON) scripts/run_benchmark.py
	$(PYTHON) scripts/fit_scaling.py
	$(PYTHON) scripts/plot_benchmark.py

figures:
	$(PYTHON) scripts/fit_scaling.py
	$(PYTHON) scripts/plot_benchmark.py

validate: smoke
	$(PYTHON) -m tests.precision_check
	$(PYTHON) -m tests.finite_depth_check
	$(PYTHON) -m tests.weak_limit
	$(PYTHON) scripts/critical_continuum.py

reproduce: benchmark validate
