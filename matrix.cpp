#include "matrix.h"
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <vector>

bool generate_matrix(int n, int k, std::vector<double>& a, std::string& error)
{
    if (k < 1 || k > 4) {
        error = "Номер формулы k должен быть от 1 до 4.";
        return false;
    }

    a.assign(static_cast<std::size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = i; j < n; ++j) {
            double v = 0.0;
            switch (k) {
                case 1:
                    v = static_cast<double>(n - (i > j ? i : j));
                    break;
                case 2:
                    v = (i == j) ? 2.0 : (std::abs(i - j) == 1 ? -1.0 : 0.0);
                    break;
                case 3:
                    if (i == j && i < n - 1) v = 1.0;
                    else if (j == n - 1 && i != n - 1) v = static_cast<double>(i + 1);
                    else if (i == n - 1 && j != n - 1) v = static_cast<double>(j + 1);
                    else if (i == n - 1 && j == n - 1) v = static_cast<double>(n);
                    break;
                case 4:
                    v = 1.0 / static_cast<double>(i + j + 1);
                    break;
            }
            a[static_cast<std::size_t>(i) * n + j] = v;
            a[static_cast<std::size_t>(j) * n + i] = v;
        }
    }
    return true;
}

bool read_matrix(const std::string& filename, int n,
                 std::vector<double>& a, std::string& error)
{
    std::ifstream in(filename);
    if (!in) {
        error = "Не удалось открыть файл: " + filename;
        return false;
    }

    std::string contents((std::istreambuf_iterator<char>(in)),
                          std::istreambuf_iterator<char>());
    for (char& ch : contents) {
        if (ch == ',' || ch == ';') ch = ' ';
    }

    std::istringstream input(contents);
    a.clear();
    a.reserve(static_cast<std::size_t>(n) * n);
    double x;
    while (input >> x) {
        if (!std::isfinite(x)) {
            error = "Матрица содержит нечисловое или бесконечное значение.";
            return false;
        }
        a.push_back(x);
        if (a.size() > static_cast<std::size_t>(n) * n) {
            error = "В файле больше n*n элементов, чем требуется.";
            return false;
        }
    }
    if (!input.eof()) {
        error = "Файл содержит данные неверного формата.";
        return false;
    }
    if (a.size() != static_cast<std::size_t>(n) * n) {
        error = "Недостаточно данных в файле: ожидалось " +
                std::to_string(static_cast<std::size_t>(n) * n) +
                ", получено " + std::to_string(a.size()) + ".";
        return false;
    }

    // Для метода Якоби требуется вещественная симметричная матрица.
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            const double x1 = a[static_cast<std::size_t>(i) * n + j];
            const double x2 = a[static_cast<std::size_t>(j) * n + i];
            const double scale = 1.0 + (std::abs(x1) > std::abs(x2) ? std::abs(x1) : std::abs(x2));
            if (std::abs(x1 - x2) > 1e-12 * scale) {
                error = "Входная матрица не является симметричной.";
                return false;
            }
        }
    }
    // Устраняем возможную погрешность симметрии.
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            double v = 0.5 * (a[static_cast<std::size_t>(i) * n + j] +
                              a[static_cast<std::size_t>(j) * n + i]);
            a[static_cast<std::size_t>(i) * n + j] = v;
            a[static_cast<std::size_t>(j) * n + i] = v;
        }
    return true;
}
