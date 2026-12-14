#include "jacobi.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <pthread.h>

namespace {

    struct MaxSearchArg {
        const double* a;
        int n;
        int tid;
        int nthreads;
        double local_max;
        int local_p;
        int local_q;
    };

    // Каждый поток ищет максимум в своих строках верхнего треугольника.
    void* max_search_worker(void* arg)
    {
        MaxSearchArg* s = static_cast<MaxSearchArg*>(arg);
        const int n = s->n;
        double best = 0.0;
        int bp = 0, bq = 1;

        for (int i = s->tid; i < n; i += s->nthreads) {
            for (int j = i + 1; j < n; ++j) {
                const double v = std::abs(s->a[static_cast<std::size_t>(i) * n + j]);
                if (v > best) {
                    best = v;
                    bp = i;
                    bq = j;
                }
            }
        }
        s->local_max = best;
        s->local_p = bp;
        s->local_q = bq;
        return nullptr;
    }

    struct RotateArg {
        double* a;
        int n;
        int tid;
        int nthreads;
        int p, q;
        double c, s;
    };

    // Каждый поток обновляет свои строки k (кроме p,q).
    void* rotate_worker(void* arg)
    {
        RotateArg* r = static_cast<RotateArg*>(arg);
        const int n = r->n;
        const int p = r->p, q = r->q;
        const double c = r->c, s = r->s;

        for (int k = r->tid; k < n; k += r->nthreads) {
            if (k == p || k == q) continue;
            const std::size_t kp = static_cast<std::size_t>(k) * n + p;
            const std::size_t kq = static_cast<std::size_t>(k) * n + q;
            const double akp = r->a[kp];
            const double akq = r->a[kq];
            const double new_kp = c * akp - s * akq;
            const double new_kq = s * akp + c * akq;
            r->a[kp] = r->a[static_cast<std::size_t>(p) * n + k] = new_kp;
            r->a[kq] = r->a[static_cast<std::size_t>(q) * n + k] = new_kq;
        }
        return nullptr;
    }

} // namespace

bool jacobi_max_pivot(int n, std::vector<double>& a,
    std::vector<double>& eigenvalues, double eps,
    int threads, std::string& error)
{
    if (n <= 0 || a.size() != static_cast<std::size_t>(n) * n || eps <= 0.0) {
        error = "Некорректные аргументы метода Якоби.";
        return false;
    }
    if (threads < 1) threads = 1;
    if (threads > n) threads = n;   // больше строк, чем n, не нужно

    double matrix_scale = 0.0;
    for (double v : a) matrix_scale = std::max(matrix_scale, std::abs(v));
    const double tolerance = eps * std::max(1.0, matrix_scale);

    if (n == 1) {
        eigenvalues.assign(1, a[0]);
        return true;
    }

    const long long max_rotations =
        std::max(1000LL, 100LL * static_cast<long long>(n) * n);

    // Буферы для аргументов потоков (переиспользуются каждую итерацию).
    std::vector<MaxSearchArg> max_args(static_cast<std::size_t>(threads));
    std::vector<RotateArg> rot_args(static_cast<std::size_t>(threads));
    std::vector<pthread_t> tids(static_cast<std::size_t>(threads));

    long long rotations = 0;
    while (rotations < max_rotations) {
        // ---- 1. Параллельный поиск максимума ----
        for (int t = 0; t < threads; ++t) {
            max_args[t] = { a.data(), n, t, threads, 0.0, 0, 1 };
            pthread_create(&tids[t], nullptr, max_search_worker, &max_args[t]);
        }
        for (int t = 0; t < threads; ++t)
            pthread_join(tids[t], nullptr);

        double max_abs = 0.0;
        int p = 0, q = 1;
        for (int t = 0; t < threads; ++t) {
            if (max_args[t].local_max > max_abs) {
                max_abs = max_args[t].local_max;
                p = max_args[t].local_p;
                q = max_args[t].local_q;
            }
        }

        if (max_abs <= tolerance) {
            eigenvalues.resize(n);
            for (int i = 0; i < n; ++i)
                eigenvalues[i] = a[static_cast<std::size_t>(i) * n + i];
            return true;
        }

        // ---- 2. Вычисление параметров вращения ----
        const std::size_t pp = static_cast<std::size_t>(p) * n + p;
        const std::size_t qq = static_cast<std::size_t>(q) * n + q;
        const std::size_t pq = static_cast<std::size_t>(p) * n + q;
        const double app = a[pp], aqq = a[qq], apq = a[pq];

        const double tau = (aqq - app) / (2.0 * apq);
        const double t = (tau >= 0.0 ? 1.0 : -1.0) /
            (std::abs(tau) + std::sqrt(1.0 + tau * tau));
        const double c = 1.0 / std::sqrt(1.0 + t * t);
        const double s = t * c;

        // ---- 3. Параллельное обновление строк/столбцов ----
        for (int th = 0; th < threads; ++th) {
            rot_args[th] = { a.data(), n, th, threads, p, q, c, s };
            pthread_create(&tids[th], nullptr, rotate_worker, &rot_args[th]);
        }
        for (int th = 0; th < threads; ++th)
            pthread_join(tids[th], nullptr);

        a[pp] = app - t * apq;
        a[qq] = aqq + t * apq;
        a[pq] = a[static_cast<std::size_t>(q) * n + p] = 0.0;
        ++rotations;
    }

    error = "Достигнут предел числа вращений; требуемая точность не достигнута.";
    return false;
}