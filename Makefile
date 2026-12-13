CXX      = g++
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra -pedantic -fopenmp
LDFLAGS  = -fopenmp

TARGET = jacobi
OBJECTS = main.o matrix.o jacobi.o

all: $(TARGET)

$(TARGET): $(OBJECTS)
	$(CXX) $(OBJECTS) -o $@ $(LDFLAGS)

main.o: main.cpp matrix.h jacobi.h
	$(CXX) $(CXXFLAGS) -c main.cpp

matrix.o: matrix.cpp matrix.h
	$(CXX) $(CXXFLAGS) -c matrix.cpp

jacobi.o: jacobi.cpp jacobi.h
	$(CXX) $(CXXFLAGS) -c jacobi.cpp

clean:
	rm -f $(OBJECTS) $(TARGET)

.PHONY: all clean
