PYTHON ?= python3
THREAD_ENV = OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
SIMULATIONS = python/simulations

.PHONY: test smoke appendix-figures simulations

test:
	$(THREAD_ENV) $(PYTHON) $(SIMULATIONS)/test_rules.py

smoke:
	$(THREAD_ENV) $(PYTHON) $(SIMULATIONS)/run.py --smoke --replicates 20 --workers 1 --output output/smoke

appendix-figures:
	$(PYTHON) $(SIMULATIONS)/appendix_figures.py --results $(SIMULATIONS)/published --output output/appendix

simulations:
	$(THREAD_ENV) $(PYTHON) $(SIMULATIONS)/run.py --replicates 2000 --workers 3 --output $(SIMULATIONS)/results/appendix_v2
