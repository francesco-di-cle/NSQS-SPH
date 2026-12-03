# Makefile — build the Newtonian engine, sph_newtonian (SPEC.md Sec. 13)
CXX ?= g++
CXXFLAGS = -O3 -march=native -fopenmp -static -std=c++17

sph_newtonian.exe: src/main.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

.PHONY: clean
clean:
	rm -f sph_newtonian.exe
