# Builds bin/ectophys, the command-line program (plain C++17, no dependencies).
# The program is one translation unit: src/apps/main.cpp includes src/ectophys.cpp, which
# includes every module (a unity build). The R interface (src/apps/r_interface.cpp) does the same.
#   make              bin/ectophys
#   make PROFILER=1   bin/ectophys_profile, which reports where the time goes (src/core/profiler.h)

CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
SOURCES := $(shell find src -name '*.cpp' -o -name '*.h' | sort)

ifeq ($(PROFILER),1)
TARGET := bin/ectophys_profile
CXXFLAGS += -DECTOPHYS_PROFILER=1
else
TARGET := bin/ectophys
endif

$(TARGET): $(SOURCES)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ src/apps/main.cpp

clean:
	rm -f bin/ectophys bin/ectophys_profile
	find src -name '*.o' -delete
	rm -rf .rcpp_cache

.PHONY: clean
