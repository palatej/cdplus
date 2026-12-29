#ifndef __cblas_3_h
#define __cblas_3_h

#include <algorithm>
#include "matrix_0.h"
#include "cblas_2.h"

namespace LCPP {

    /** C := alpha * op(A) * op(B) + beta * C. C is m-by-n, op(A) m-by-k, op(B) k-by-n. */
    template <typename T>
    struct GEMM {
    public:

        GEMM() {}

        void operator()(bool transA, bool transB, int m, int n, int k, T alpha, const T* A, int lda, const T*B, int ldb, T beta,  T* C, int ldc);

    private:
    };

    template <typename T>
    void GEMM<T>::operator()(bool transA, bool transB, int m, int n, int k, T alpha, const T* A, int lda, const T* B, int ldb, T beta, T* C, int ldc) {
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        T one = NUMCPP::CONSTANTS<T>::ONE;
        if (m == 0 || n == 0 || ((alpha == zero || k == 0) && beta == one)) {
            return;
        }
        bool nota = !transA;
        bool notb = !transB;


        for (int j = 0; j < n; j++) {
            int cj = j * ldc;
            // scale column j of C by beta
            if (beta == zero) {
                for (int i = 0; i < m; i++) {
                    C[cj + i] = zero;
                }
            }
            else if (beta != one) {
                for (int i = 0; i < m; i++) {
                    C[cj + i] *= beta;
                }
            }
            if (alpha == zero) {
                continue;
            }
            if (nota) {
                // C(:,j) += alpha * sum_l A(:,l) * op(B)(l,j)
                if (notb) {
                    int bj = j * ldb;
                    for (int l = 0; l < k; l++) {
                        T blj = B[l + bj];
                        T t = alpha * blj;
                        if (t != zero) {
                            int al = l * lda;
                            for (int i = 0; i < m; i++) {
                                C[cj + i] += t * A[al + i];
                            }
                        }
                    }
                }
                else {
                    for (int l = 0; l < k; l++) {
                        T blj = B[j + l * ldb];
                        T t = alpha * blj;
                        if (t != zero) {
                            int al = l * lda;
                            for (int i = 0; i < m; i++) {
                                C[cj + i] += t * A[al + i];
                            }
                        }
                    }
                }
            }
            else {
                // C(i,j) += alpha * dot(A(:,i), op(B)(:,j))
                for (int i = 0; i < m; i++) {
                    int ai = i * lda;
                    T t = zero;
                    if (notb) {
                        int bj = j * ldb;
                        for (int l = 0; l < k; l++) {
                            T blj = B[l + bj];
                            t += A[ai + l] * blj;
                        }
                    }
                    else {
                        for (int l = 0; l < k; l++) {
                            T blj = B[j + l * ldb];
                            t += A[ai + l] * blj;
                        }
                    }
                    C[cj + i] += alpha * t;
                }
            }
        }
    }

    /// <summary>
    /// op( A )*X = alpha*B (left),   or   X*op( A ) = alpha*B (right)
    /// op( A ) = A   or   op( A ) = A'
    /// A is a unit, or non-unit, upper or lower triangular matrix
    /// X is overwritten on B
    /// </summary>
    /// <typeparam name="T"></typeparam>
    template <typename T>
    struct TRSM {
    public:

        TRSM() { }

        void operator()(Side side, Triangular uplo, bool tA, bool unit, int m, int n, T alpha, const T* A, int lda, T* B, int ldb);

    private:
    };

    template<typename T>
    void TRSM<T>::operator() (Side side, Triangular uplo, bool transpose, bool diagonal, int m, int n, T alpha, const T* A, int lda, T* B, int ldb) {
        if (m == 0 || n == 0) {
            return;
        }
        bool lside = side == LCPP::Side::LEFT;
        bool upper = uplo == LCPP::Triangular::UPPER;
        bool nounit = ! diagonal;
        bool notrans = ! transpose;
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        T one = NUMCPP::CONSTANTS<T>::ONE;

        if (alpha == zero) {
            for (int j = 0; j < n; j++) {
                int jldb = j * ldb;
                for (int i = 0; i < m; i++) {
                    B[i + jldb] = zero;
                }
            }
            return;
        }

        if (lside) {
            if (notrans) {
                if (upper) {
                    // B := alpha * inv(A) * B, A upper
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        if (alpha != one) {
                            for (int i = 0; i < m; i++) {
                                B[bj + i] *= alpha;
                            }
                        }
                        for (int kk = m - 1; kk >= 0; kk--) {
                            if (B[bj + kk] != zero) {
                                int ak =  kk * lda;
                                if (nounit) {
                                    B[bj + kk] /= A[ak + kk];
                                }
                                T t = B[bj + kk];
                                for (int i = 0; i < kk; i++) {
                                    B[bj + i] -= t * A[ak + i];
                                }
                            }
                        }
                    }
                }
                else {
                    // A lower
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        if (alpha != one) {
                            for (int i = 0; i < m; i++) {
                                B[bj + i] *= alpha;
                            }
                        }
                        for (int kk = 0; kk < m; kk++) {
                            if (B[bj + kk] != zero) {
                                int ak = kk * lda;
                                if (nounit) {
                                    B[bj + kk] /= A[ak + kk];
                                }
                                T t = B[bj + kk];
                                for (int i = kk + 1; i < m; i++) {
                                    B[bj + i] -= t * A[ak + i];
                                }
                            }
                        }
                    }
                }
            }
            else {
                if (upper) {
                    // B := alpha * inv(A^T) * B, A upper
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        for (int i = 0; i < m; i++) {
                            int ai = i * lda;
                            T t = alpha * B[bj + i];
                            for (int kk = 0; kk < i; kk++) {
                                t -= A[ai + kk] * B[bj + kk];
                            }
                            if (nounit) {
                                t /= A[ai + i];
                            }
                            B[bj + i] = t;
                        }
                    }
                }
                else {
                    // A lower
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        for (int i = m - 1; i >= 0; i--) {
                            int ai = i * lda;
                            T t = alpha * B[bj + i];
                            for (int kk = i + 1; kk < m; kk++) {
                                t -= A[ai + kk] * B[bj + kk];
                            }
                            if (nounit) {
                                t /= A[ai + i];
                            }
                            B[bj + i] = t;
                        }
                    }
                }
            }
        }
        else {
            if (notrans) {
                if (upper) {
                    // B := alpha * B * inv(A), A upper
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        int aj = j * lda;
                        if (alpha != one) {
                            for (int i = 0; i < m; i++) {
                                B[bj + i] *= alpha;
                            }
                        }
                        for (int kk = 0; kk < j; kk++) {
                            T akj = A[aj + kk];
                            if (akj != zero) {
                                int bk = kk * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] -= akj * B[bk + i];
                                }
                            }
                        }
                        if (nounit) {
                            T t = one / A[aj + j];
                            for (int i = 0; i < m; i++) {
                                B[bj + i] *= t;
                            }
                        }
                    }
                }
                else {
                    // A lower
                    for (int j = n - 1; j >= 0; j--) {
                        int bj = j * ldb;
                        int aj = j * lda;
                        if (alpha != one) {
                            for (int i = 0; i < m; i++) {
                                B[bj + i] *= alpha;
                            }
                        }
                        for (int kk = j + 1; kk < n; kk++) {
                            T akj = A[aj + kk];
                            if (akj != zero) {
                                int bk = kk * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] -= akj * B[bk + i];
                                }
                            }
                        }
                        if (nounit) {
                            T t = one / A[aj + j];
                            for (int i = 0; i < m; i++) {
                                B[bj + i] *= t;
                            }
                        }
                    }
                }
            }
            else {
                if (upper) {
                    // B := alpha * B * inv(A^T), A upper
                    for (int kk = n - 1; kk >= 0; kk--) {
                        int bk = kk * ldb;
                        int ak = kk * lda;
                        if (nounit) {
                            T t = one / A[ak + kk];
                            for (int i = 0; i < m; i++) {
                                B[bk + i] *= t;
                            }
                        }
                        for (int j = 0; j < kk; j++) {
                            T ajk = A[ak + j];
                            if (ajk != zero) {
                                int bj = j * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] -= ajk * B[bk + i];
                                }
                            }
                        }
                        if (alpha != one) {
                            for (int i = 0; i < m; i++) {
                                B[bk + i] *= alpha;
                            }
                        }
                    }
                }
                else {
                    // A lower
                    for (int kk = 0; kk < n; kk++) {
                        int bk = kk * ldb;
                        int ak = kk * lda;
                        if (nounit) {
                            T t = one / A[ak + kk];
                            for (int i = 0; i < m; i++) {
                                B[bk + i] *= t;
                            }
                        }
                        for (int j = kk + 1; j < n; j++) {
                            T ajk = A[ak + j];
                            if (ajk != zero) {
                                int bj = j * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] -= ajk * B[bk + i];
                                }
                            }
                        }
                        if (alpha != one) {
                            for (int i = 0; i < m; i++) {
                                B[bk + i] *= alpha;
                            }
                        }
                    }
                }
            }
        }
    }

    /**
     * B := alpha * op(A) * B (side = 'L') or B := alpha * B * op(A)
     * (side = 'R'). B is m-by-n, A is triangular.
     */
    template <typename T>
    struct TRMM {
    public:

        TRMM() {}

        void operator()(Side side, Triangular uplo, bool ttranspose, bool diagonal, int m, int n, T alpha, const T* A, int lda, T* B, int ldb);

    private:
    };

    template<typename T>
    void TRMM<T>::operator() (Side side, Triangular uplo, bool transpose, bool diagonal, int m, int n, T alpha, const T* A, int lda, T* B, int ldb) {
        if (m == 0 || n == 0) {
            return;
        }
        bool lside = side == LCPP::Side::LEFT;
        bool upper = uplo == LCPP::Triangular::UPPER;
        bool nounit = !diagonal;
        bool notrans = !transpose;
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        T one = NUMCPP::CONSTANTS<T>::ONE;

        if (alpha == zero) {
            for (int j = 0; j < n; j++) {
                int jldb = j * ldb;
                for (int i = 0; i < m; i++) {
                    B[i + jldb] = zero;
                }
            }
            return;
        }

        if (lside) {
            if (notrans) {
                if (upper) {
                    // B := alpha * A * B, A upper
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        for (int kk = 0; kk < m; kk++) {
                            if (B[bj + kk] != zero) {
                                int ak = kk * lda;
                                T t = alpha * B[bj + kk];
                                for (int i = 0; i < kk; i++) {
                                    B[bj + i] += t * A[ak + i];
                                }
                                if (nounit) {
                                    t *= A[ak + kk];
                                }
                                B[bj + kk] = t;
                            }
                        }
                    }
                }
                else {
                    // A lower
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        for (int kk = m - 1; kk >= 0; kk--) {
                            if (B[bj + kk] != zero) {
                                int ak = kk * lda;
                                T t = alpha * B[bj + kk];
                                B[bj + kk] = t;
                                if (nounit) {
                                    B[bj + kk] *= A[ak + kk];
                                }
                                for (int i = kk + 1; i < m; i++) {
                                    B[bj + i] += t * A[ak + i];
                                }
                            }
                        }
                    }
                }
            }
            else {
                if (upper) {
                    // B := alpha * A^T * B, A upper
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        for (int i = m - 1; i >= 0; i--) {
                            int ai = i * lda;
                            T t = B[bj + i];
                            if (nounit) {
                                t *= A[ai + i];
                            }
                            for (int kk = 0; kk < i; kk++) {
                                t += A[ai + kk] * B[bj + kk];
                            }
                            B[bj + i] = alpha * t;
                        }
                    }
                }
                else {
                    // A lower
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        for (int i = 0; i < m; i++) {
                            int ai = i * lda;
                            T t = B[bj + i];
                            if (nounit) {
                                t *= A[ai + i];
                            }
                            for (int kk = i + 1; kk < m; kk++) {
                                t += A[ai + kk] * B[bj + kk];
                            }
                            B[bj + i] = alpha * t;
                        }
                    }
                }
            }
        }
        else {
            if (notrans) {
                if (upper) {
                    // B := alpha * B * A, A upper
                    for (int j = n - 1; j >= 0; j--) {
                        int bj = j * ldb;
                        int aj = j * lda;
                        T t = alpha;
                        if (nounit) {
                            t *= A[aj + j];
                        }
                        for (int i = 0; i < m; i++) {
                            B[bj + i] *= t;
                        }
                        for (int kk = 0; kk < j; kk++) {
                            T akj = A[aj + kk];
                            if (akj != zero) {
                                T t2 = alpha * akj;
                                int bk = kk * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] += t2 * B[bk + i];
                                }
                            }
                        }
                    }
                }
                else {
                    // A lower
                    for (int j = 0; j < n; j++) {
                        int bj = j * ldb;
                        int aj = j * lda;
                        T t = alpha;
                        if (nounit) {
                            t *= A[aj + j];
                        }
                        for (int i = 0; i < m; i++) {
                            B[bj + i] *= t;
                        }
                        for (int kk = j + 1; kk < n; kk++) {
                            T akj = A[aj + kk];
                            if (akj != zero) {
                                T t2 = alpha * akj;
                                int bk = kk * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] += t2 * B[bk + i];
                                }
                            }
                        }
                    }
                }
            }
            else {
                if (upper) {
                    // B := alpha * B * A^T, A upper
                    for (int kk = 0; kk < n; kk++) {
                        int bk = kk * ldb;
                        int ak = kk * lda;
                        for (int j = 0; j < kk; j++) {
                            T ajk = A[ak + j];
                            if (ajk != zero) {
                                T t = alpha * ajk;
                                int bj = j * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] += t * B[bk + i];
                                }
                            }
                        }
                        T t = alpha;
                        if (nounit) {
                            t *= A[ak + kk];
                        }
                        if (t != one) {
                            for (int i = 0; i < m; i++) {
                                B[bk + i] *= t;
                            }
                        }
                    }
                }
                else {
                    // A lower
                    for (int kk = n - 1; kk >= 0; kk--) {
                        int bk = kk * ldb;
                        int ak = kk * lda;
                        for (int j = kk + 1; j < n; j++) {
                            T ajk = A[ak + j];
                            if (ajk != zero) {
                                T t = alpha * ajk;
                                int bj = j * ldb;
                                for (int i = 0; i < m; i++) {
                                    B[bj + i] += t * B[bk + i];
                                }
                            }
                        }
                        T t = alpha;
                        if (nounit) {
                            t *= A[ak + kk];
                        }
                        if (t != one) {
                            for (int i = 0; i < m; i++) {
                                B[bk + i] *= t;
                            }
                        }
                    }
                }
            }
        }
    }
}

#endif
