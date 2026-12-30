CXX ?= g++
CPPFLAGS ?=
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
OPENMP ?= -fopenmp
PREFIX ?= /usr/local
PYTHON ?= python3
SOURCES := $(wildcard src/*.cpp)
OBJECTS := $(patsubst src/%.cpp,build/%.o,$(SOURCES))

.PHONY: all test install clean
all: build/altann-core

build/%.o: src/%.cpp src/altann.hpp
	mkdir -p build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(OPENMP) -MMD -MP -c $< -o $@

build/altann-core: $(OBJECTS)
	$(CXX) $(CXXFLAGS) $(OPENMP) $(OBJECTS) $(LDFLAGS) -o $@

CPP_TESTS := search ranking score_models spliced_codons adaptive_k
LIBRARY_OBJECTS := $(filter-out build/main.o build/local.o build/score.o,$(OBJECTS))

# Unit tests that include local.cpp or score.cpp compile them with the test.
build/test_%: tests/test_%.cpp $(LIBRARY_OBJECTS) src/altann.hpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(OPENMP) -Isrc $< $(LIBRARY_OBJECTS) $(LDFLAGS) -o $@

test: all $(addprefix build/test_,$(CPP_TESTS))
	set -e; for t in $(CPP_TESTS); do ./build/test_$$t; done
	$(PYTHON) -m unittest discover -s tests -v

# The launcher resolves the Python frontend relative to its installation prefix.
install: all
	install -d $(DESTDIR)$(PREFIX)/bin $(DESTDIR)$(PREFIX)/share/altann/altann
	install -m 755 bin/altann build/altann-core $(DESTDIR)$(PREFIX)/bin/
	install -m 644 altann/*.py $(DESTDIR)$(PREFIX)/share/altann/altann/
	install -m 644 LICENSE THIRD_PARTY.md AUTHORS.md $(DESTDIR)$(PREFIX)/share/altann/

clean:
	rm -rf build

-include $(OBJECTS:.o=.d)
