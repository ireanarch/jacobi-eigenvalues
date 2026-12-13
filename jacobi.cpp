#include "jacobi.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <omp.h>

bool jacobi_max_pivot(int n, std::vector<double>& a,
                      std::vector<double>& eigenvalues, double eps,
                      std::string& error)
{
    if (n <= 0 || a.size() != static_cast<std::size_t>(n) * n || eps <= 0.0) {
        error = "Некорректные аргументы метода Якоби.";
        return false;
    }

    double matrix_scale = 0.0;
    for (double v : a) matrix_scale = std::max(matrix_scale, std::abs(v));
    const double tolerance = eps * std::max(1.0, matrix_scale);

    if (n == 1) {
        eigenvalues.assign(1, a[0]);
        return true;
    }

    // Ограничитель защищает от бесконечного цикла при некорректных данных.
    const long long max_rotations =
        std::max(1000LL, 100LL * static_cast<long long>(n) * n);

    long long rotations = 0;
    while (rotations < max_rotations) {
        double max_abs = 0.0;
        int p = 0, q = 1;

        // Параллельный поиск максимального по модулю внедиагонального элемента.
        #pragma omp parallel
        {
            double local_max = 0.0;
            int local_p = 0, local_q = 1;

            #pragma omp for nowait
            for (int i = 0; i < n; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    const double v = std::abs(a[static_cast<std::size_t>(i) * n + j]);
                    if (v > local_max) {
                        local_max = v;
                        local_p = i;
                        local_q = j;
                    }
                }
            }

            #pragma omp critical
            {
                if (local_max > max_abs) {
                    max_abs = local_max;
                    p = local_p;
                    q = local_q;
                }
            }
        }

        if (max_abs <= tolerance) {
            eigenvalues.resize(n);
            for (int i = 0; i < n; ++i)
                eigenvalues[i] = a[static_cast<std::size_t>(i) * n + i];
            return true;
        }

        const std::size_t pp = static_cast<std::size_t>(p) * n + p;
        const std::size_t qq = static_cast<std::size_t>(q) * n + q;
        const std::size_t pq = static_cast<std::size_t>(p) * n + q;
        const double app = a[pp], aqq = a[qq], apq = a[pq];

        // Устойчивая формула для тангенса угла вращения.
        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0 ? 1.0 : -1.0) /
                         (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        // Обновление двух затронутых столбцов/строк. Каждая итерация пишет
        // в собственные пары симметричных ячеек, поэтому гонок данных нет.
        #pragma omp parallel for schedule(static)
        for (int k = 0; k < n; ++k) {
            if (k == p || k == q) continue;
            const std::size_t kp = static_cast<std::size_t>(k) * n + p;
            const std::size_t kq = static_cast<std::size_t>(k) * n + q;
            const double akp = a[kp];
            const double akq = a[kq];
            const double new_kp = c * akp - s * akq;
            const double new_kq = s * akp + c * akq;
            a[kp] = a[static_cast<std::size_t>(p) * n + k] = new_kp;
            a[kq] = a[static_cast<std::size_t>(q) * n + k] = new_kq;
        }

        a[pp] = app - t * apq;
        a[qq] = aqq + t * apq;
        a[pq] = a[static_cast<std::size_t>(q) * n + p] = 0.0;
        ++rotations;
    }

    error = "Достигнут предел числа вращений; требуемая точность не достигнута.";
    return false;
}
