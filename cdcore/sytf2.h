#ifndef __lcpp_sytf2_h
#define __lcpp_sytf2_h

#include "matrix.h"
#include "matrix_0.h"
#include "cblas_3.h"

namespace LCPP {

    /**
     * Translation of LAPACK DSYTF2 (unblocked): factorization of a real symmetric
     * matrix A using the Bunch-Kaufman diagonal pivoting method:
     *
     *     A = U * D * U^T   or   A = L * D * L^T
     *
     * where U (or L) is a product of permutation and unit upper (lower)
     * triangular matrices, and D is symmetric and block diagonal with 1-by-1 and
     * 2-by-2 diagonal blocks.
     *
     * Conventions (same as the rest of the library):
     *  - Column-major storage, 0-based: A(i,j) = A[i + j * lda].
     *  - Relies on Blas1.idamax / dswap / dscal, Blas2.dsyr and Dlamch.
     *
     * Arguments:
     *  - uplo: 'U' (upper triangle of A is stored) or 'L' (lower triangle).
     *    The other triangle is never referenced nor modified.
     *  - n: order of A.
     *  - a (lda >= max(1,n)): on entry the symmetric matrix; on exit the block
     *    diagonal matrix D and the multipliers used to obtain the factor U (or L)
     *    (see LAPACK DSYTF2 for the exact storage).
     *  - ipiv (length >= n, from ipivOff): details of the interchanges and the
     *    block structure of D. Since indices are 0-based, the LAPACK sign
     *    convention is expressed with the bitwise complement:
     *      . ipiv[k] >= 0 : D(k,k) is a 1-by-1 block and rows/columns k and
     *                       ipiv[k] were interchanged;
     *      . ipiv[k] < 0  : D is 2-by-2 at (k-1,k) [uplo='U', then
     *                       ipiv[k] == ipiv[k-1]] or at (k,k+1) [uplo='L', then
     *                       ipiv[k] == ipiv[k+1]], and rows/columns k-1 (resp.
     *                       k+1) and ~ipiv[k] were interchanged.
     *    For a non-negative value p this is LAPACK's IPIV = p + 1; for a negative
     *    value it is exactly LAPACK's IPIV (-(p0 + 1) == ~p0).
     *
     * Returns info (LAPACK numbering, i.e. 1-based):
     *  - 0 : successful exit;
     *  - k > 0 : D(k,k) is exactly zero (the factorization has been completed
     *    but D is singular, so dividing by D in a solver would fail). Only the
     *    first such k is reported.
     *
     * Throws IllegalArgumentException for invalid arguments.
     */
    template <typename T>
    class SYTF2 {
    public:

        SYTF2() {}

        int operator()(Triangular uplo, int n, T* A, int lda, int* ipiv);

        /** (1 + sqrt(17)) / 8, the Bunch-Kaufman pivoting threshold. */
    private:

        static inline const T ALPHA = (NUMCPP::CONSTANTS<T>::ONE + std::sqrt((T)17.0)) / (T)8.0;


    };

    template <typename T>
    int SYTF2<T>::operator()(Triangular uplo, int n, T* A, int lda, int* ipiv) {
        if (n < 0) {
            throw LCPP::lcpp_exception("dsytf2: negative order");
        }
        if (lda < std::max(1, n)) {
            throw LCPP::lcpp_exception("dsytf2: invalid leading dimension");
        }
        int info = 0;
        T sfmin = NUMCPP::CONSTANTS<T>::SAFE_MIN;
        T one = NUMCPP::CONSTANTS<T>::ONE;

        IAMAX<T> iamax;
        SWAP<T> swap;
        SYR<T> syr;
        SCAL<T> scal;

        if (uplo == Triangular::UPPER) {
            // Factorize A as U*D*U^T, working from the last column backwards.
            int k = n - 1;
            while (k >= 0) {
                int kstep = 1;
                int kp;
                int kk0 = k + k * lda; // A(k,k)
                T absakk = std::abs(A[kk0]);

                // imax = row of the largest off-diagonal entry in column k.
                int imax = 0;
                T colmax = 0.0;
                if (k > 0) {
                    imax = iamax(k, A+ k * lda, 1);
                    colmax = std::abs(A[imax + k * lda]);
                }

                if (std::max(absakk, colmax) == 0.0 || std::isnan(absakk)) {
                    // Column k is zero (or NaN): set info and continue.
                    if (info == 0) {
                        info = k + 1;
                    }
                    kp = k;
                }
                else {
                    if (absakk >= ALPHA * colmax) {
                        kp = k; // no interchange, 1x1
                    }
                    else {
                        // rowmax = largest off-diagonal entry in row imax.
                        int jmax = imax + 1 + iamax(k - imax, A+imax + (imax + 1) * lda, lda);
                        T rowmax = std::abs(A[imax + jmax * lda]);
                        if (imax > 0) {
                            jmax = iamax(imax, A+ imax * lda, 1);
                            rowmax = std::max(rowmax, std::abs(A[jmax + imax * lda]));
                        }
                        if (absakk >= ALPHA * colmax * (colmax / rowmax)) {
                            kp = k; // no interchange, 1x1
                        }
                        else if (std::abs(A[imax + imax * lda]) >= ALPHA * rowmax) {
                            kp = imax; // interchange k and imax, 1x1
                        }
                        else {
                            kp = imax; // interchange k-1 and imax, 2x2
                            kstep = 2;
                        }
                    }

                    int kk = k - kstep + 1;
                    if (kp != kk) {
                        // Interchange rows and columns kk and kp in the leading
                        // submatrix A(0:k, 0:k).
                        swap(kp, A + kk * lda, 1, A + kp * lda, 1);
                        swap(kk - kp - 1, A + (kp + 1) + kk * lda, 1, A + kp + (kp + 1) * lda, lda);
                        T t = A[kk + kk * lda];
                        A[kk + kk * lda] = A[kp + kp * lda];
                        A[kp + kp * lda] = t;
                        if (kstep == 2) {
                            t = A[(k - 1) + k * lda];
                            A[(k - 1) + k * lda] = A[kp + k * lda];
                            A[kp + k * lda] = t;
                        }
                    }

                    // Update the leading submatrix.
                    if (kstep == 1) {
                        // 1x1 pivot block D(k): A := A - (1/D(k)) * x * x^T, x = A(0:k-1,k).
                        if (std::abs(A[kk0]) >= sfmin) {
                            T r1 = one / A[kk0];
                            syr(uplo, k, -r1, A + k * lda, 1, A, lda);
                            scal(k, r1, A + k * lda, 1);
                        }
                        else {
                            T d11 = A[kk0];
                            for (int ii = 0; ii < k; ii++) {
                                A[ii + k * lda] /= d11;
                            }
                            syr(uplo, k, -d11, A + k * lda, 1, A, lda);
                        }
                    }
                    else if (k > 1) {
                        // 2x2 pivot block D(k-1:k, k-1:k).
                        T d12 = A[(k - 1) + k * lda];
                        T d22 = A[(k - 1) + (k - 1) * lda] / d12;
                        T d11 = A[kk0] / d12;
                        T t = one / (d11 * d22 - one);
                        d12 = t / d12;
                        for (int j = k - 2; j >= 0; j--) {
                            T wkm1 = d12 * (d11 * A[j + (k - 1) * lda] - A[j + k * lda]);
                            T wk = d12 * (d22 * A[j + k * lda] - A[j + (k - 1) * lda]);
                            for (int i = j; i >= 0; i--) {
                                A[i + j * lda] = A[i + j * lda]
                                    - A[i + k * lda] * wk
                                    - A[i + (k - 1) * lda] * wkm1;
                            }
                            A[j + k * lda] = wk;
                            A[j + (k - 1) * lda] = wkm1;
                        }
                    }
                }

                // Store the pivot details.
                if (kstep == 1) {
                    ipiv[k] = kp;
                }
                else {
                    ipiv[k] = ~kp;
                    ipiv[k - 1] = ~kp;
                }
                k -= kstep;
            }
        }
        else {
            // Factorize A as L*D*L^T, working from the first column forwards.
            int k = 0;
            while (k < n) {
                int kstep = 1;
                int kp;
                int kk0 = k + k * lda; // A(k,k)
                T absakk = std::abs(A[kk0]);

                // imax = row of the largest off-diagonal entry in column k.
                int imax = 0;
                T colmax = 0.0;
                if (k < n - 1) {
                    imax = k + 1 + iamax(n - k - 1, A + (k + 1) + k * lda, 1);
                    colmax = std::abs(A[imax + k * lda]);
                }

                if (std::max(absakk, colmax) == 0.0 || std::isnan(absakk)) {
                    if (info == 0) {
                        info = k + 1;
                    }
                    kp = k;
                }
                else {
                    if (absakk >= ALPHA * colmax) {
                        kp = k;
                    }
                    else {
                        // rowmax = largest off-diagonal entry in row imax.
                        int jmax = k + iamax(imax - k, A + imax + k * lda, lda);
                        T rowmax = std::abs(A[imax + jmax * lda]);
                        if (imax < n - 1) {
                            jmax = imax + 1 + iamax(n - imax - 1, A + (imax + 1) + imax * lda, 1);
                            rowmax = std::max(rowmax, std::abs(A[jmax + imax * lda]));
                        }
                        if (absakk >= ALPHA * colmax * (colmax / rowmax)) {
                            kp = k;
                        }
                        else if (std::abs(A[imax + imax * lda]) >= ALPHA * rowmax) {
                            kp = imax;
                        }
                        else {
                            kp = imax;
                            kstep = 2;
                        }
                    }

                    int kk = k + kstep - 1;
                    if (kp != kk) {
                        // Interchange rows and columns kk and kp in the trailing
                        // submatrix A(k:n-1, k:n-1).
                        if (kp < n - 1) {
                            swap(n - kp - 1, A + (kp + 1) + kk * lda, 1, A + (kp + 1) + kp * lda, 1);
                        }
                        swap(kp - kk - 1, A + (kk + 1) + kk * lda, 1, A + kp + (kk + 1) * lda, lda);
                        T t = A[kk + kk * lda];
                        A[kk + kk * lda] = A[kp + kp * lda];
                        A[kp + kp * lda] = t;
                        if (kstep == 2) {
                            t = A[(k + 1) + k * lda];
                            A[(k + 1) + k * lda] = A[kp + k * lda];
                            A[kp + k * lda] = t;
                        }
                    }

                    // Update the trailing submatrix.
                    if (kstep == 1) {
                        if (k < n - 1) {
                            int m = n - k - 1;
                            int x0 = (k + 1) + k * lda;
                            int c0 = (k + 1) + (k + 1) * lda;
                            if (std::abs(A[kk0]) >= sfmin) {
                                T d11 = one / A[kk0];
                                syr(uplo, m, -d11, A + x0, 1, A + c0, lda);
                                scal(m, d11, A + x0, 1);
                            }
                            else {
                                T d11 = A[kk0];
                                for (int ii = 0; ii < m; ii++) {
                                    A[x0 + ii] /= d11;
                                }
                                syr(uplo, m, -d11, A + x0, 1, A + c0, lda);
                            }
                        }
                    }
                    else if (k < n - 2) {
                        // 2x2 pivot block D(k:k+1, k:k+1).
                        T d21 = A[(k + 1) + k * lda];
                        T d11 = A[(k + 1) + (k + 1) * lda] / d21;
                        T d22 = A[kk0] / d21;
                        T t = one / (d11 * d22 - one);
                        d21 = t / d21;
                        for (int j = k + 2; j < n; j++) {
                            T wk = d21 * (d11 * A[j + k * lda] - A[j + (k + 1) * lda]);
                            T wkp1 = d21 * (d22 * A[j + (k + 1) * lda] - A[j + k * lda]);
                            for (int i = j; i < n; i++) {
                                A[i + j * lda] = A[i + j * lda]
                                    - A[i + k * lda] * wk
                                    - A[i + (k + 1) * lda] * wkp1;
                            }
                            A[j + k * lda] = wk;
                            A[j + (k + 1) * lda] = wkp1;
                        }
                    }
                }

                // Store the pivot details.
                if (kstep == 1) {
                    ipiv[k] = kp;
                }
                else {
                    ipiv[k] = ~kp;
                    ipiv[k + 1] = ~kp;
                }
                k += kstep;
            }
        }
        return 0;
    }
}

#endif

