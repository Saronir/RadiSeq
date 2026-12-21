# Use only inside the isolated snapshot prepared by phase10.sh.
# Both passes deliberately use the same object paths. Force the rebuild
# between passes with -B so GCC can reuse the .gcda files beside the objects.
PERF := lto
include Makefile.native
ifeq ($(PGO),generate)
override CXXFLAGS += -fprofile-generate -fprofile-update=atomic
else ifeq ($(PGO),use)
override CXXFLAGS += -fprofile-use -fprofile-partial-training -Werror=missing-profile -Werror=coverage-mismatch
else
$(error PGO must be generate or use)
endif
