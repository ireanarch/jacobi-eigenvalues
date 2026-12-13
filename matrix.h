#ifndef MATRIX_H
#define MATRIX_H

#include <string>
#include <vector>

// Заполняет симметричную матрицу по одной из формул k=1..4.
bool generate_matrix(int n, int k, std::vector<double>& a, std::string& error);

// Читает ровно n*n чисел из файла. Разделители: пробелы, табуляция, запятые, ';'.
bool read_matrix(const std::string& filename, int n,
                 std::vector<double>& a, std::string& error);

#endif
