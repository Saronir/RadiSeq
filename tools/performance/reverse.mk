# Include after Makefile.native, including in the temporary phase 3 checkout.
DRIVER := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))../../tests/reverse_complement_benchmark.cpp
RC_OBJECTS := $(filter-out $(OBJDIR)/radiSeqSimulator.o,$(OBJECTS))
.PHONY: reverse-micro
reverse-micro: $(OBJDIR)/reverse_micro
$(OBJDIR)/reverse_micro: $(DRIVER) $(RC_OBJECTS)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(DRIVER) $(RC_OBJECTS) $(LDFLAGS) $(LDLIBS) -o $@
