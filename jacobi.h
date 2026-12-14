#ifndef JACOBI_H
#define JACOBI_H

#include <string>
#include <vector>

// По завершении eigenvalues содержит все n собственных значений.
// threads — число потоков (>=1).
bool jacobi_max_pivot(int n, std::vector<double>& a,
    std::vector<double>& eigenvalues, double eps,
    int threads, std::string& error);

#endif
