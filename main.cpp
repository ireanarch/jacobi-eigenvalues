#include "matrix.h"
#include "jacobi.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>

static bool parse_int(const char* s, int& value)
{
    char* end = nullptr;
    errno = 0;
    long v = std::strtol(s, &end, 10);
    if (errno || end == s || *end != '\0' || v < 1 || v > 100000000)
        return false;
    value = static_cast<int>(v);
    return true;
}

static bool parse_double(const char* s, double& value)
{
    char* end = nullptr;
    errno = 0;
    value = std::strtod(s, &end);
    return !errno && end != s && *end == '\0' && std::isfinite(value) && value > 0.0;
}

static void print_matrix(const double* a, int rows, int cols, int m)
{
    const int r = std::min(rows, m);
    const int c = std::min(cols, m);
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < c; ++j)
            std::printf(" %10.3e", a[static_cast<std::size_t>(i) * cols + j]);
        std::printf("\n");
    }
}

int main(int argc, char** argv)
{
    if (argc != 5 && argc != 6) {
        std::cerr << "Использование:\n"
                  << "  " << argv[0] << " n m eps k [filename]\n"
                  << "  k=0: чтение матрицы из filename; k=1..4: генерация по формуле.\n";
        return 1;
    }

    int n, m, k;
    double eps;
    if (!parse_int(argv[1], n) || !parse_int(argv[2], m) ||
        !parse_double(argv[3], eps)) {
        std::cerr << "Ошибка: n и m должны быть положительными целыми, eps > 0.\n";
        return 1;
    }
    char* end = nullptr;
    errno = 0;
    long kval = std::strtol(argv[4], &end, 10);
    if (errno || end == argv[4] || *end != '\0' || kval < 0 || kval > 4) {
        std::cerr << "Ошибка: k должен быть целым числом от 0 до 4.\n";
        return 1;
    }
    k = static_cast<int>(kval);

    if ((k == 0 && argc != 6) || (k != 0 && argc != 5)) {
        std::cerr << "Для k=0 требуется filename; для k=1..4 filename не указывается.\n";
        return 1;
    }
    if (static_cast<unsigned long long>(n) * n >
        static_cast<unsigned long long>(std::vector<double>().max_size())) {
        std::cerr << "Слишком большая размерность матрицы.\n";
        return 1;
    }

    std::vector<double> a;
    std::string error;
    if (k == 0) {
        if (!read_matrix(argv[5], n, a, error)) {
            std::cerr << "Ошибка ввода: " << error << "\n";
            return 1;
        }
    } else if (!generate_matrix(n, k, a, error)) {
        std::cerr << "Ошибка инициализации: " << error << "\n";
        return 1;
    }

    std::cout << "Исходная матрица (показано не более " << m << "x" << m << "):\n";
    print_matrix(a.data(), n, n, m);

    // Инварианты исходной симметричной матрицы.
    double trace0 = 0.0, frobenius2 = 0.0;
    #pragma omp parallel for reduction(+:trace0,frobenius2) schedule(static)
    for (int i = 0; i < n; ++i) {
        trace0 += a[static_cast<std::size_t>(i) * n + i];
        for (int j = 0; j < n; ++j) {
            const double v = a[static_cast<std::size_t>(i) * n + j];
            frobenius2 += v * v;
        }
    }

    std::vector<double> eigenvalues;
    const double start = omp_get_wtime();
    const bool ok = jacobi_max_pivot(n, a, eigenvalues, eps, error);
    const double elapsed = omp_get_wtime() - start;

    if (!ok) {
        std::cerr << "Ошибка решения: " << error << "\n";
        return 2;
    }

    std::sort(eigenvalues.begin(), eigenvalues.end(), std::greater<double>());
    std::cout << "\nСобственные значения (по убыванию, показано не более "
              << m << "):\n";
    print_matrix(eigenvalues.data(), 1, n, m);

    double sum = 0.0, sum_squares = 0.0;
    for (double v : eigenvalues) {
        sum += v;
        sum_squares += v * v;
    }
    std::cout << std::scientific << std::setprecision(6);
    std::cout << "\nНевязка первого инварианта: " << std::abs(trace0 - sum) << "\n";
    std::cout << "Невязка второго инварианта: " << std::abs(frobenius2 - sum_squares) << "\n";
    std::cout << "Время решения: " << elapsed << " с\n";
    std::cout << "Число потоков OpenMP: " << omp_get_max_threads() << "\n";
    return 0;
}
