PYTHON ?= python3
PDFLATEX ?= pdflatex

.PHONY: audit search papers clean

audit:
	mkdir -p results
	$(PYTHON) scripts/recovered/verify_all_occupancy_tails.py > results/recovered_original_260.log
	$(PYTHON) scripts/recovered/audit_occupancy_tails.py > results/recovered_poisson_audit.log
	$(PYTHON) scripts/recovered/verify_fixed_sample_occupancy.py > results/recovered_fixed_audit.log
	$(PYTHON) scripts/verify_exact.py > results/exact_verification.log
	$(PYTHON) scripts/verify_poisson_independent.py > results/independent_poisson.log

search:
	mkdir -p results
	OPENBLAS_NUM_THREADS=1 $(PYTHON) scripts/search_counterexamples.py > results/counterexample_search.log

papers:
	mkdir -p build
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error -output-directory=build paper/poissonized.tex > build/poissonized.stdout
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error -output-directory=build paper/poissonized.tex > build/poissonized.stdout
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error -output-directory=build paper/fixed_sample.tex > build/fixed_sample.stdout
	$(PDFLATEX) -interaction=nonstopmode -halt-on-error -output-directory=build paper/fixed_sample.tex > build/fixed_sample.stdout
	cp build/poissonized.pdf build/fixed_sample.pdf paper/

clean:
	rm -rf build
