#ifndef __lcpp_sytrs_h
#define __lcpp_sytrs_h

#include "matrix.h"
#include "matrix_0.h"
#include "cblas_3.h"

namespace LCPP {

    /**
     * Translation of LAPACK DSYTRS: solves A * X = B with A symmetric, using the
     * Bunch-Kaufman factorization A = U*D*U^T or A = L*D*L^T computed by
     * {@link Dsytf2#dsytf2}.
     *
     * Conventions (same as the rest of the library):
     *  - Column-major storage, 0-based: A(i,j) = a[aOff + i + j * lda],
     *    B(i,j) = b[bOff + i + j * ldb].
     *  - ipiv is the 0-based array produced by Dsytf2: ipiv[k] >= 0 for a 1-by-1
     *    block with interchange k <-> ipiv[k]; ipiv[k] < 0 for a 2-by-2 block with
     *    interchange to row ~ipiv[k] (see Dsytf2).
     *
     * Arguments:
     *  - uplo: must be the same value as used for the factorization.
     *  - n: order of A; nrhs: number of right-hand sides.
     *  - a, aOff, lda (lda >= max(1,n)): factored matrix from Dsytf2.
     *  - b, bOff, ldb (ldb >= max(1,n)): on entry the n-by-nrhs right-hand sides,
     *    on exit the solution X.
     *
     * As in LAPACK, no singularity test is made: if D has an exactly zero
     * diagonal entry (sytf2 returned info > 0), the result contains Inf / NaN.
     */
    template <typename T>
    class SYTRS {
    public:

        SYTRS() {}

        int operator()(Triangular uplo, int n, int nrhs, const T* A, int lda, int* ipiv, T* B, int ldb);

    };

    template <typename T>
    int SYTRS<T>::operator()(Triangular uplo, int n, int nrhs, const T* A, int lda, int* ipiv, T* B, int ldb) {

        if (n < 0 || nrhs < 0) {
            throw LCPP::lcpp_exception("sytrs: negative dimension");
        }
        if (lda < std::max(1, n) || ldb < std::max(1, n)) {
            throw LCPP::lcpp_exception("sytrs: invalid leading dimension");
        }
        if (n == 0 || nrhs == 0) {
            return;
        }
        T one = NUMCPP::CONSTANTS<T>::ONE;
        SCAL<T> scal;
        SWAP<T> swap;
        GER<T> ger;
        GEMV<T> gemv;
        if (uplo == Triangular::UPPER) {
            // First solve U*D*X = B, where U = P(n)*U(n)* ... *P(k)*U(k)* ...
            int k = n - 1;
            while (k >= 0) {
                int piv = ipiv[k];
                int klda = k * lda;
                if (piv >= 0) {
                    // 1x1 diagonal block: interchange rows k and piv.
                    if (piv != k) {
                        swap(nrhs, B + k, ldb, B + piv, ldb);
                    }
                    // Multiply by inv(U(k)), where U(k) is the transformation
                    // stripping off the k-th column.
                    ger(k, nrhs, -one, A + klda, 1, B + k, ldb, B, ldb);
                    // Multiply by the inverse of the diagonal block.
                    scal(nrhs, one / A[k + klda], B + k, ldb);
                    k -= 1;
                }
                else {
                    // 2x2 diagonal block: interchange rows k-1 and ~piv.
                    int kp = ~piv;
                    if (kp != k - 1) {
                        swap(nrhs, B + k - 1, ldb, B + kp, ldb);
                    }
                    ger(k - 1, nrhs, -one, A + klda, 1, B + k, ldb, B, ldb);
                    ger(k - 1, nrhs, -one, A + (k - 1) * lda, 1, B + k - 1, ldb, B, ldb);
                    // Multiply by the inverse of the diagonal block.
                    T akm1k = A[(k - 1) + klda];
                    T akm1 = A[(k - 1) + (k - 1) * lda] / akm1k;
                    T ak = A[k + klda] / akm1k;
                    T denom = akm1 * ak - 1.0;
                    for (int j = 0; j < nrhs; j++) {
                        int jb = j * ldb;
                        T bkm1 = B[jb + k - 1] / akm1k;
                        T bk = B[jb + k] / akm1k;
                        B[jb + k - 1] = (ak * bkm1 - bk) / denom;
                        B[jb + k] = (akm1 * bk - bkm1) / denom;
                    }
                    k -= 2;
                }
            }

            // Next solve U^T * X = B.
            k = 0;
            while (k < n) {
                int piv = ipiv[k];
                int klda = k * lda;
                if (piv >= 0) {
                    // 1x1 diagonal block: multiply by inv(U^T(k)).
                    gemv(true, k, nrhs, -one, B, ldb, A + klda, 1, one, B + k, ldb);
                    if (piv != k) {
                        swap(nrhs, B + k, ldb, B + piv, ldb);
                    }
                    k += 1;
                }
                else {
                    // 2x2 diagonal block at (k, k+1).
                    gemv(true, k, nrhs, -one, B, ldb, A + klda, 1, one, B + k, ldb);
                    gemv(true, k, nrhs, -one, B, ldb, A + (k + 1) * lda, 1, one, B + k + 1, ldb);
                    int kp = ~piv;
                    if (kp != k) {
                        swap(nrhs, B + k, ldb, B + kp, ldb);
                    }
                    k += 2;
                }
            }

        }
        else {

        }
        return 0;
    }

}

#endif

