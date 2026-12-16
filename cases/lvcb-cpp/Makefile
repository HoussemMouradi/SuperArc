CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic
HEADERS := $(wildcard src/*.hpp src/*/*.hpp)
.PHONY: all test
all: build/arc2d build/arc3d
build/arc2d: src/2d/main.cpp $(HEADERS)
build/arc3d: src/3d/main.cpp $(HEADERS)
build/test: tests/test.cpp $(HEADERS)
build/arc2d build/arc3d build/test:
	mkdir -p build
	$(CXX) $(CXXFLAGS) -Isrc $< -o $@
test: all build/test
	./build/test
	bash tests/restart.sh
	python3 -m unittest discover -s tests
