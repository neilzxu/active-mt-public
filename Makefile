PYTHON ?= python3
THREAD_ENV = OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
APPENDIX = python/rebuttal_simulations

.PHONY: test smoke appendix-figures simulations

test:
	$(THREAD_ENV) $(PYTHON) $(APPENDIX)/test_rules.py

smoke:
	$(THREAD_ENV) $(PYTHON) $(APPENDIX)/run.py --smoke --replicates 20 --workers 1 --output output/smoke

appendix-figures:
	$(PYTHON) $(APPENDIX)/appendix_figures.py --results $(APPENDIX)/published --output output/appendix

simulations:
	$(THREAD_ENV) $(PYTHON) $(APPENDIX)/run.py --replicates 2000 --workers 3 --output $(APPENDIX)/results/appendix_v2
