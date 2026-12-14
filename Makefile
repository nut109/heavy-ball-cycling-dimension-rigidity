PYTHON ?= python3

.PHONY: all verify-all verify-all-logged explore sha256 pdf clean

all: sha256 verify-all

# Run both independent zero-dependency exact algebraic verifiers (~6 s total)
verify-all:
	$(PYTHON) code/certify_minimal_dimension.py
	$(PYTHON) code/verify_cross_check.py

# Re-run both verifiers with full UTC/host/Python/SHA-256 provenance headers into logs_repro/
verify-all-logged:
	@set -e; \
	mkdir -p logs_repro; \
	for pair in \
		"$(PYTHON) code/certify_minimal_dimension.py:certify_exact_fraction.log" \
		"$(PYTHON) code/verify_cross_check.py:verify_cross_check.log"; do \
		cmd="$${pair%%:*}"; out="logs_repro/$${pair##*:}"; \
		echo "Running $$cmd -> $$out"; \
		{ \
			echo "=== REPRODUCIBILITY PROVENANCE ==="; \
			date -u +"UTC timestamp : %Y-%m-%dT%H:%M:%SZ"; \
			echo "Host / Kernel : $$(uname -a)"; \
			echo "Python        : $$($(PYTHON) --version)"; \
			echo "Source SHA256 :"; \
			(command -v sha256sum >/dev/null 2>&1 && sha256sum code/certify_minimal_dimension.py code/verify_cross_check.py || shasum -a 256 code/certify_minimal_dimension.py code/verify_cross_check.py); \
			echo "Command       : $$cmd"; \
			echo "======================================================================"; \
		} > "$$out"; \
		$$cmd >> "$$out" 2>&1 || { echo "FAILED: $$cmd (see $$out)" >&2; exit 1; }; \
	done

# Reproduce Section 6 sharpness & diagnostic exploration (requires numpy)
explore:
	$(PYTHON) scripts/explore_dimension_bounds.py

# Verify SHA-256 checksums against SHA256SUMS
sha256:
	@(command -v sha256sum >/dev/null 2>&1 && sha256sum -c SHA256SUMS || shasum -a 256 -c SHA256SUMS)

# Compile paper/main.pdf from source (3 passes)
pdf:
	cd paper && pdflatex -interaction=nonstopmode main.tex && pdflatex -interaction=nonstopmode main.tex && pdflatex -interaction=nonstopmode main.tex

clean:
	rm -rf logs_repro paper/*.aux paper/*.log paper/*.out paper/*.toc paper/*.fls paper/*.fdb_latexmk paper/*.synctex.gz
