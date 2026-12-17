#ifndef __cblas_3_h
#define __cblas_3_h

#include <algorithm>
#include "matrix_0.h"

namespace LCPP {

    /// <summary>
    /// op( A )*X = alpha*B (left),   or   X*op( A ) = alpha*B (right)
    /// op( A ) = A   or   op( A ) = A'
    /// A is a unit, or non-unit, upper or lower triangular matrix
    /// X is overwritten on B
    /// </summary>
    /// <typeparam name="T"></typeparam>
    template <typename T>
    class TRSM {
    public:

        TRSM() {}

        void operator()(Side side, Triangular uplo, bool tA, bool unit, int m, int n, T alpha, const T* A, int lda, T* B, int ldb);

    private:
        void checkInput(Side side, int m, int n, int lda, int ldb);
    };

    template<typename T>
    void TRSM<T>::checkInput(Side side, int m, int n, int lda, int ldb) {
        int nrowa = (side == Side::LEFT) ? m : n;
        int info = 0;
        if (m < 0)
            info = 5;
        else if (n < 0)
            info = 6;
        else if (lda < std::max(1, nrowa))
            info = 9;
        else if (ldb < std::max(1, m))
            info = 11;
        if (info != 0)
            throw lcpp_exception("TRSM", info);
    }
    template<typename T>
    void TRSM<T>::operator() (Side side, Triangular uplo, bool tA, bool unit, int m, int n, T alpha, const T* A, int lda, T* B, int ldb) {
        checkInput(side, m, n, lda, ldb);
        if (m == 0 || n == 0)
            return;
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        if (alpha == zero) {
            T* CBi = B;
            for (int i = 0; i < n; ++i, CBi += ldb) {
                for (int j = 0; j < m; ++j) {
                    CBi[j] = zero;
                }
            }
            return;
        }
        T one = NUMCPP::CONSTANTS<T>::ONE;
        T* Bj = B;
        const T* CA_last = A + (m - 1) * lda;
        T* CB_last = B + (n - 1) * ldb;
        if (side == Side::LEFT) {
            if (!tA) {
                //  A * X = alpha * B
                if (uplo == Triangular::UPPER) {
                    for (int j = 0; j < n; ++j, Bj += ldb) {
                        if (alpha != 1) {
                            for (int i = 0; i < m; ++i) {
                                Bj[i] *= alpha;
                            }
                        }
                        const T* Ak = CA_last;
                        for (int k = m - 1; k >= 0; --k, Ak -= lda) {
                            if (Bj[k] != zero) {
                                if (!unit) {
                                    Bj[k] /= Ak[k];
                                }
                                for (int i = 0; i < k; ++i) {
                                    Bj[i] -= Bj[k] * Ak[i];
                                }
                            }
                        }
                    }
                }
                else {
                    for (int j = 0; j < n; ++j, Bj += ldb) {
                        T* b = Bj, * bend = b + m;
                        if (alpha != 1) {
                            //while (b != bend)
                            //    *b++ *= alpha;
                            for (int i = 0; i < m; ++i) {
                                Bj[i] *= alpha;
                            }
                        }
                        b = Bj;
                        //const T* akk = A;
                        //while (b != bend) {
                        //    if (*b != zero) {
                        //        if (!unit) {
                        //            *b /= *akk;
                        //        }
                        //        T* bi = b + 1;
                        //        const T* aki = akk;
                        //        while (bi != bend) {
                        //            *bi++ -= *b * *++aki;
                        //        }
                        //    }
                        //    ++b;
                        //    akk += lda + 1;
                        //}
                        for (int k = 0; k < m; ++k) {
                            if (Bj[k] != zero) {
                                const T* Ak = A + k * lda;
                                if (! unit) {
                                    Bj[k] /= Ak[k];
                                }
                                for (int i = k + 1; i < m; ++i) {
                                    Bj[i] -= Bj[k] * Ak[i];
                                }
                            }

                        }
                    }
                }
            }
            else {
                //  A' * X = alpha * B
                if (uplo == Triangular::UPPER) {
                    for (int j = 0; j < n; ++j, Bj += ldb) {
                        const T* Ai = A;
                        for (int i = 0; i < m; ++i, Ai += lda) {
                            T tmp = alpha * Bj[i];
                            for (int k = 0; k < i; ++k) {
                                tmp -= Ai[k] * Bj[k];
                            }
                            if (! unit)
                                tmp /= Ai[i];
                            Bj[i] = tmp;
                        }
                    }
                }
                else {
                    for (int j = 0; j < n; ++j, Bj += ldb) {
                        const T* Ai = CA_last;
                        for (int i = m - 1; i >= 0; --i, Ai -= lda) {
                            T tmp = alpha * Bj[i];
                            for (int k = i + 1; k < m; ++k) {
                                tmp -= Ai[k] * Bj[k];
                            }
                            if (! unit)
                                tmp /= Ai[i];
                            Bj[i] = tmp;
                        }
                    }
                }
            }
        }
        // side = right
        else {
            if (!tA) {
                //  X * A = alpha * B or X = alpha * B * inv(A)
                if (uplo == Triangular::UPPER) {
                    const T* Aj = A;
                    for (int j = 0; j < n; ++j, Bj += ldb, Aj += lda) {
                        if (alpha != one) {
                            for (int i = 0; i < m; ++i) {
                                Bj[i] *= alpha;
                            }
                        }
                        T* Bk = B;
                        for (int k = 0; k < j; ++k, Bk += ldb) {
                            if (Aj[k] != zero) {
                                for (int i = 0; i < m; ++i) {
                                    Bj[i] -= Aj[k] * Bk[i];
                                }
                            }
                        }
                        if (! unit) {
                            T tmp = one / Aj[j];
                            for (int i = 0; i < m; ++i) {
                                Bj[i] *= tmp;
                            }
                        }
                    }
                }
                else {
                    T* Bj = CB_last;
                    const T* Aj = A + (n - 1) * lda;
                    for (int j = n - 1; j >= 0; --j, Bj -= ldb, Aj -= lda) {
                        if (alpha != one) {
                            for (int i = 0; i < m; ++i)
                                Bj[i] *= alpha;
                        }
                        T* Bk = Bj + ldb;
                        for (int k = j + 1; k < n; ++k, Bk += ldb) {
                            if (Aj[k] != zero){
                                for (int i = 0; i < m; ++i) {
                                    Bj[i] -= Aj[k] * Bk[i];
                                }
                            }
                        }
                        if (! unit) {
                            T tmp = one / Aj[j];
                            for (int i = 0; i < m; ++i) {
                                Bj[i] *= tmp;
                            }
                        }
                    }
                }
            }
            else {
                //  X * A' = alpha * B  or X = alpha * B * inv(A')
                if (uplo == Triangular::UPPER) {
                    const T* Ak = A + (n - 1) * lda;
                    T* Bk = B + (n - 1) * ldb;
                    for (int k = n - 1; k >= 0; --k, Ak -= lda, Bk -= ldb) {
                        if (! unit) {
                            T tmp = one / Ak[k];
                            for (int i = 0; i < m; ++i) {
                                Bk[i] *= tmp;
                            }
                        }
                        T* Bj = B;
                        for (int j = 0; j < k; ++j, Bj += ldb) {
                            if (Ak[j] != zero) {
                                T tmp = Ak[j];
                                for (int i = 0; i < m; ++i) {
                                    Bj[i] -= tmp * Bk[i];
                                }
                            }
                        }
                        if (alpha != one) {
                            for (int i = 0; i < m; ++i) {
                                Bj[i] *= alpha;
                            }
                        }
                    }
                }
                else {
                    const T* Ak = A;
                    T* Bk = B;
                    for (int k = 0; k < n; ++k, Ak += lda, Bk += ldb) {
                        if (! unit) {
                            T tmp = one / Ak[k];
                            for (int i = 0; i < m; ++i)
                                Bk[i] *= tmp;
                        }
                        T* Bj = Bk + ldb;
                        for (int j = k + 1; j < n; ++j, Bj += ldb) {
                            if (Ak[j] != zero) {
                                T tmp = Ak[j];
                                for (int i = 0; i < m; ++i) {
                                    Bj[i] -= tmp * Bk[i];
                                }
                            }
                        }
                        if (alpha != one) {
                            for (int i = 0; i < m; ++i) {
                                Bk[i] *= alpha;
                            }
                        }
                    }
                }
            }
        }
    }
}

#endif
