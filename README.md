# Jacobi eigenvalues — POSIX threads
Linux, C++17, pthreads. Build: `make` (g++ with -pthread).

Usage: `./jacobi n m eps k [filename] [threads]`.
The filename is required only for k=0. Threads default to 1 and are capped at n.
Examples: `./jacobi 4 4 1e-14 2 4`; `./jacobi 2 2 1e-14 0 a.txt 2`.

The solver selects the global maximum absolute off-diagonal entry using cached row maxima. A persistent team updates disjoint entries and refreshes row maxima, with barriers separating phases. The stopping criterion is max off-diagonal <= eps/max(1,n-1), an absolute bound in exact arithmetic. Floating-point rounding limits accuracy. Memory is n²+O(n) in array elements (plus thread stacks). Worst-case cubic time is not guaranteed: invalidated row maxima can require full rescans. No OpenMP is used.

Timing: Time is Jacobi solver wall time. Residual time includes original matrix invariant sums and final eigenvalue sums and residuals. Total time is independently measured wall time from entry to main through input, allocation, matrix generation or reading, invariant sums, Jacobi, sorting, residual computation and flushing the output preceding Total time. It excludes printing Total time itself and final cleanup. All times are in seconds.
