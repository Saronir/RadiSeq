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
