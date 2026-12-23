# Jacobi eigenvalues (Linux, OpenMP)
Build: `make`. Run: `OMP_NUM_THREADS=4 ./jacobi n m eps k [filename]`.
Input files contain whitespace-separated finite numbers and must be symmetric.
Absolute stopping criterion: max off-diagonal <= eps/(n-1).
Row maxima are cached; invalidated rows are rescanned. This improves typical work but does not guarantee O(n^3) worst-case work. OpenMP is used for n >= 64.
Residual 2 uses the squared Frobenius norm minus the sum of squared eigenvalues.
