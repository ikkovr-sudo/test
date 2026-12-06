CXX ?= g++
CXXFLAGS ?= -std=c++14 -Wall -Wextra -Wpedantic -O2

.PHONY: all test clean

all: grid_uncertainty

grid_uncertainty: grid_uncertainty.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

test: grid_uncertainty
	./grid_uncertainty --self-test

clean:
	rm -f grid_uncertainty
