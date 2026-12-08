CXX ?= g++
CXXFLAGS ?= -O3 -march=native -fopenmp

flag_poincare: flag_poincare.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

check: flag_poincare
	python3 compare.py

clean:
	rm -f flag_poincare

.PHONY: check clean
