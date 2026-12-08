CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -fopenmp
# add -march=native only if you compile and run on the same kind of CPU

flag_poincare: flag_poincare.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

check: flag_poincare
	python3 compare.py

clean:
	rm -f flag_poincare

.PHONY: check clean
