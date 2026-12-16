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

.PHONY: resource-test resources resource-figures resource-dark resource-refine resource-audit

resource-test:
	$(PYTHON) -m unittest tests.test_schedule tests.test_resource_cost \
		tests.test_resource_limits tests.test_refine_cmi tests.test_refine_measured -v

resource-dark:
	$(PYTHON) scripts/check_dark_mode.py

resource-refine:
	$(PYTHON) scripts/refine_cmi.py
	$(PYTHON) scripts/refine_measured.py
	$(PYTHON) scripts/extend_dark.py

resource-audit:
	$(PYTHON) scripts/check_resources.py
	$(PYTHON) scripts/audit_patches.py
	$(PYTHON) scripts/check_refinements.py

resources: resource-test resource-dark
	$(PYTHON) scripts/resource_scan.py
	$(PYTHON) scripts/optimize_resources.py
	$(PYTHON) scripts/validate_schedule.py
	$(MAKE) resource-refine
	$(MAKE) resource-audit
	$(MAKE) resource-figures

resource-figures:
	$(PYTHON) scripts/plot_resources.py
