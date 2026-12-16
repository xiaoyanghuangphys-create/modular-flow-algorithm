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

.PHONY: resource-test resources resource-figures resource-dark

resource-test:
	$(PYTHON) -m unittest tests.test_schedule tests.test_resource_cost -v

resource-dark:
	$(PYTHON) scripts/check_dark_mode.py

resources: resource-test resource-dark
	$(PYTHON) scripts/resource_scan.py
	$(PYTHON) scripts/optimize_resources.py
	$(PYTHON) scripts/validate_schedule.py
	$(PYTHON) scripts/check_resources.py
	$(PYTHON) scripts/plot_resources.py

resource-figures:
	$(PYTHON) scripts/plot_resources.py
