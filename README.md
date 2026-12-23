# Jacobi eigenvalues (Linux, OpenMP)
Build: `make`. Run: `OMP_NUM_THREADS=4 ./jacobi n m eps k [filename]`.
Input files contain whitespace-separated finite numbers and must be symmetric.
Absolute stopping criterion: max off-diagonal <= eps/(n-1).
Row maxima are cached; invalidated rows are rescanned. This improves typical work but does not guarantee O(n^3) worst-case work. OpenMP is used for n >= 64.
Residual 2 uses the squared Frobenius norm minus the sum of squared eigenvalues.

Timing: Time is Jacobi solver wall time. Residual time includes original matrix invariant sums and final eigenvalue sums and residuals. Total time is independently measured wall time from entry to main through input, allocation, matrix generation or reading, invariant sums, Jacobi, sorting, residual computation and flushing the output preceding Total time. It excludes printing Total time itself and final cleanup. All times are in seconds.
