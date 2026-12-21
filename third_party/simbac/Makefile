# Build the bundled SimBac as `bacgwasim-simbac`. Needs a C++ compiler and GSL.
#   make                          # build here
#   make install PREFIX=$CONDA_PREFIX
CXX ?= g++
CXXFLAGS ?= -O3
PREFIX ?= /usr/local
LDLIBS = -lgsl -lgslcblas -lm
BIN = bacgwasim-simbac

$(BIN): $(wildcard *.cpp) $(wildcard *.h)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(wildcard *.cpp) $(LDFLAGS) $(LDLIBS) -o $@

install: $(BIN)
	mkdir -p $(DESTDIR)$(PREFIX)/bin
	cp $(BIN) $(DESTDIR)$(PREFIX)/bin/

clean:
	rm -f $(BIN)

.PHONY: install clean
