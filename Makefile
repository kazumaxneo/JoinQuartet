CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall
jq4: jq4.cpp
	$(CXX) $(CXXFLAGS) -fopenmp $< -lz -o $@
test: jq4
	python3 test.py
.PHONY: test
