CXX ?= g++
CXXFLAGS ?= -O3 -march=native
FLAGS = -std=c++17 -ffp-contract=off -Wall -Wno-misleading-indentation -Wno-aggressive-loop-optimizations -fPIC -pthread
SRC = src/block.cpp src/graph.cpp src/export.cpp
libsheets.so: $(SRC) src/common.h src/graph.h src/mincut.h
	$(CXX) $(CXXFLAGS) $(FLAGS) -shared $(SRC) -lz -o $@.tmp && mv $@.tmp $@
clean:
	rm -f libsheets.so
.PHONY: clean
