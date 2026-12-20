# Include from repository Makefile, or use: make -f Makefile -f tests/integration/integration.mk integration-test
PYTHON ?= python3
INTEGRATION_ARGS ?=
.PHONY: integration-test integration-simulation
integration-test: RadiSeq
	$(PYTHON) tests/integration/run.py $(INTEGRATION_ARGS)
integration-simulation: RadiSeq
	$(PYTHON) tests/integration/run.py --simulation-only $(INTEGRATION_ARGS)

.PHONY: integration-replay
integration-replay: RadiSeq
	$(PYTHON) tests/integration/test_mutation_replay.py


# Optional pinned upstream executable/data can be supplied via INDUCE_ARGS.
INDUCE_ARGS ?=
.PHONY: integration-induce
integration-induce: RadiSeq
	$(PYTHON) tests/integration/test_induce_seq.py $(INDUCE_ARGS)

.PHONY: integration-modes
integration-modes: RadiSeq
	$(PYTHON) tests/integration/test_simulation_modes.py

.PHONY: integration-safety
integration-safety: RadiSeq
	$(PYTHON) tests/integration/test_release_safety.py

# Scientific and performance report suite; does not replace fast regressions.
VALIDATION_ARGS ?= --out integration-results/validation-$$(date -u +%Y%m%dT%H%M%S)-$$$$
.PHONY: validation-suite validation-diagnostics-test
validation-suite: RadiSeq
	$(PYTHON) tests/validation/run_suite.py $(VALIDATION_ARGS)
validation-diagnostics-test:
	$(PYTHON) tests/validation/test_diagnostics.py
