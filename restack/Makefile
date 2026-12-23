CXX ?= g++
CXXFLAGS ?= -O3 -march=native
restacklib/librestack.so: src/sheets.cpp src/winding.cpp
	$(CXX) $(CXXFLAGS) -std=c++17 -fPIC -shared -fopenmp $^ -o $@
clean:
	rm -f restacklib/librestack.so
.PHONY: clean
