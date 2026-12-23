CXX = g++
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra -pedantic -fopenmp
jacobi: main.cpp matrix.cpp jacobi.cpp matrix.h jacobi.h
	$(CXX) $(CXXFLAGS) main.cpp matrix.cpp jacobi.cpp -o jacobi
clean:
	rm -f jacobi
.PHONY: clean
