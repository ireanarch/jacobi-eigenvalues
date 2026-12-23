#pragma once
#include <string>
#include <vector>
bool jacobi_max_pivot(int n, std::vector<double>& a, std::vector<double>& x, double eps, int threads, std::string& error);
