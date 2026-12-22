# Native C++17 build. Keep the original profiler target alongside RadiSeq.
# CXX, CXXFLAGS and OBJDIR can be overridden for local development.
OBJDIR ?= objects
include Makefile.native

.PHONY: test clean-profiler
all: RadiSeqProfiler

RadiSeqProfiler: $(OBJDIR)/radiSeqProfiler.o
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ $(LDLIBS) -o $@
$(OBJDIR)/radiSeqProfiler.o: radiSeqProfiler/radiSeqProfiler.cpp
	@mkdir -p $(OBJDIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@
-include $(OBJDIR)/radiSeqProfiler.d

LIBOBJECTS := $(filter-out $(OBJDIR)/radiSeqSimulator.o,$(OBJECTS))
# The Python smoke driver expects objects/sequencing_smoke.
objects/sequencing_smoke: tests/sequencing_smoke.cpp $(LIBOBJECTS)
	@mkdir -p objects
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF objects/sequencing_smoke.d $< $(LIBOBJECTS) $(LDFLAGS) $(LDLIBS) -o $@
objects/genome_edit_map_test: tests/genome_edit_map_test.cpp
	@mkdir -p objects
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF objects/genome_edit_map_test.d $< $(LDFLAGS) $(LDLIBS) -o $@
objects/sdd_edit_map_test: tests/sdd_edit_map_test.cpp $(LIBOBJECTS)
	@mkdir -p objects
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF objects/sdd_edit_map_test.d $< $(LIBOBJECTS) $(LDFLAGS) $(LDLIBS) -o $@
-include objects/sequencing_smoke.d objects/genome_edit_map_test.d objects/sdd_edit_map_test.d

PYTHON ?= python3
test: test-example objects/sequencing_smoke objects/genome_edit_map_test objects/sdd_edit_map_test
	$(PYTHON) tests/test_sequencing.py
	./objects/genome_edit_map_test
	./objects/sdd_edit_map_test

.PHONY: test-example
test-example: $(TARGET)
	$(PYTHON) tests/test_example.py $(TARGET)

clean: clean-profiler
clean-profiler:
	rm -f RadiSeqProfiler objects/sequencing_smoke* objects/genome_edit_map_test* objects/sdd_edit_map_test*

include tests/integration/integration.mk

# Link the same implementation and profile reader as the simulator.
.PHONY: test-quality-sampler quality-benchmark
test: test-quality-sampler
test-quality-sampler: $(OBJDIR)/quality_sampler_test
	./$(OBJDIR)/quality_sampler_test
quality-benchmark: $(OBJDIR)/quality_benchmark
$(OBJDIR)/quality_sampler_test $(OBJDIR)/quality_benchmark: $(OBJDIR)/%: tests/%.cpp $(LIBOBJECTS)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF $@.d $< $(LIBOBJECTS) $(LDFLAGS) $(LDLIBS) -o $@
-include $(OBJDIR)/quality_sampler_test.d $(OBJDIR)/quality_benchmark.d

.PHONY: test-reverse-complement
test: test-reverse-complement
test-reverse-complement: $(OBJDIR)/reverse_complement_test
	./$(OBJDIR)/reverse_complement_test
$(OBJDIR)/reverse_complement_test: tests/reverse_complement_test.cpp $(OBJDIR)/reverse_complement.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF $@.d $< $(OBJDIR)/reverse_complement.o $(LDFLAGS) -o $@
-include $(OBJDIR)/reverse_complement_test.d

.PHONY: test-base-call
test: test-base-call
test-base-call: $(OBJDIR)/base_call_test
	./$(OBJDIR)/base_call_test
$(OBJDIR)/base_call_test: tests/base_call_test.cpp $(OBJDIR)/base_call.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF $@.d $< $(OBJDIR)/base_call.o $(LDFLAGS) -o $@
-include $(OBJDIR)/base_call_test.d
$(OBJDIR)/base_call_benchmark: tests/base_call_benchmark.cpp $(OBJDIR)/base_call.o
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -MF $@.d $< $(OBJDIR)/base_call.o $(LDFLAGS) -o $@
-include $(OBJDIR)/base_call_benchmark.d

.PHONY: test-fastq-buffer
test: test-fastq-buffer
test-fastq-buffer: $(OBJDIR)/fastq_buffer_test
	./$(OBJDIR)/fastq_buffer_test
$(OBJDIR)/fastq_buffer_test: tests/fastq_buffer_test.cpp include/fastq_buffer.h
	@mkdir -p $(OBJDIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) -o $@

.PHONY: test-fastq-writev
test: test-fastq-writev
test-fastq-writev: $(OBJDIR)/fastq_writev_test
	./$(OBJDIR)/fastq_writev_test
$(OBJDIR)/fastq_writev_test: tests/fastq_writev_test.cpp include/fastq_writev.h
	@mkdir -p $(OBJDIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) -o $@
