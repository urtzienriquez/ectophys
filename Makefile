# Builds bin/ectophys, the command-line program (plain C++17, no dependencies).
# Every .cpp under src/ is compiled, except the R interface (src/apps/r_interface.cpp).

CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
SOURCES := $(shell find src -name '*.cpp' ! -path 'src/apps/r_interface.cpp' | sort)
HEADERS := $(shell find src -name '*.h' | sort)

bin/ectophys: $(SOURCES) $(HEADERS)
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) -o $@ $(SOURCES)

clean:
	rm -f bin/ectophys
	find src -name '*.o' -delete
	rm -rf .rcpp_cache

.PHONY: clean
