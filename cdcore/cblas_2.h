#ifndef __cblas_2_h
#define __cblas_2_h

#include "cblas_1.h"

namespace LCPP {

    /**
      * y := alpha * op(A) * x + beta * y, where A is m-by-n and op is
      * identity or transpose.
      */
    template <typename T>
    struct GEMV {

    public:

        GEMV() {}

        void operator()(bool transpose, int m, int n, T alpha, const T* a, int lda, const T* x, int incx, T beta, T* y, int incy);

    };

    template <typename T>
    void GEMV<T>::operator()(bool transpose, int m, int n, T alpha, const T* a, int lda, const T* x, int incx, T beta, T* y, int incy) {
        bool notrans = !transpose;
        int lenx = notrans ? n : m;
        int leny = notrans ? m : n;

        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        T one = NUMCPP::CONSTANTS<T>::ONE;

        // y := beta * y
        if (beta != one) {
            for (int i = 0, iy = 0; i < leny; i++, iy += incy) {
                y[iy] = (beta == 0.0) ? 0.0 : beta * y[iy];
            }
        }
        if (alpha == zero) {
            return;
        }
        if (notrans) {
            // y += alpha * A * x : column-oriented update
            for (int j = 0, jx = 0; j < n; j++, jx += incx) {
                T t = alpha * x[jx];
                if (t != zero) {
                    int col = j * lda;
                    for (int i = 0, iy = 0; i < m; i++, iy += incy) {
                        y[iy] += t * a[col + i];
                    }
                }
            }
        }
        else {
            // y += alpha * A^T * x : dot product with each column
            for (int j = 0, jy = 0; j < n; j++, jy += incy) {
                int col = j * lda;
                T t = zero;
                for (int i = 0, ix = 0; i < m; i++, ix += incx) {
                    t += a[col + i] * x[ix];
                }
                y[jy] += alpha * t;
            }
        }
    }


    /// <summary>
    ///  performs the rank 1 operation
    /// A = alpha * x * y' + A,
    /// </summary>
    /// <typeparam name="T"></typeparam>
    template <typename T>
    struct GER {
    public:

        GER() {}

        void operator()(int m, int n, T alpha, const T* x, int incx, const T* y, int incy, T* A, int lda);

    };

    template <typename T>
    void GER<T>::operator()(int m, int n, T alpha, const T* x, int incx, const T* y, int incy, T* A, int lda) {
        int info = 0;
        if (m < 0)
            info = 1;
        else if (n < 0)
            info = 2;
        else if (incx == 0)
            info = 5;
        else if (incy == 0)
            info = 7;
        else if (lda < std::max(1, m))
            info = 9;
        if (info != 0)
            throw lcpp_exception("ger", info);
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        if (m == 0 || n == 0 || alpha == zero)
            return;
        int jy = 0;
        if (incy < 0)
            jy = incy * (n - 1);
        if (incx == 1) {
            for (int j = 0; j < n; ++j, jy += incy) {
                T ycur = y[jy];
                if (ycur != zero) {
                    T tmp = alpha * ycur;
                    T* C = A + lda * j;
                    for (int i = 0; i < m; ++i) {
                        C[i] += x[i] * tmp;
                    }
                }
            }
        }
        else {
            int kx = 0;
            if (incx < 0)
                kx = incx * (m - 1);
            for (int j = 0; j < n; ++j, jy += incy) {
                T ycur = y[jy];
                if (ycur != zero) {
                    T tmp = alpha * ycur;
                    T* C = A + lda * j;
                    for (int i = 0, ix = kx; i < m; ++i, ix += incx) {
                        C[i] += x[ix] * tmp;
                    }
                }
            }
        }
    }

    /** x := op(A) * x, where A is n-by-n triangular. */
    template <typename T>
    struct TRMV {

    public:

        TRMV() {}

        void operator()(Triangular uplo, bool transpose, bool diagonal, int n, const T* a, int lda, T* x, int incx);

    };

    template <typename T>
    void TRMV<T>::operator()(Triangular uplo, bool transpose, bool diagonal, int n, const T* a, int lda, T* x, int incx) {
        if (n == 0) {
            return;
        }
        bool upper = uplo == Triangular::UPPER;
        bool nounit = !diagonal;
        bool notrans = !transpose;
        T zero = NUMCPP::CONSTANTS<T>::ZERO;

        if (notrans) {
            if (upper) {
                // x := A*x, process columns left to right
                for (int j = 0, jx = 0; j < n; j++, jx += incx) {
                    T t = x[jx];
                    if (t != zero) {
                        int col = j * lda;
                        for (int i = 0, ix = 0; i < j; i++, ix += incx) {
                            x[ix] += t * a[col + i];
                        }
                        if (nounit) {
                            x[jx] *= a[col + j];
                        }
                    }
                }
            }
            else {
                // x := A*x, lower: process columns right to left
                for (int j = n - 1, jx = (n - 1) * incx; j >= 0; j--, jx -= incx) {
                    T t = x[jx];
                    if (t != zero) {
                        int col = j * lda;
                        for (int i = n - 1, ix = (n - 1) * incx; i > j; i--, ix -= incx) {
                            x[ix] += t * a[col + i];
                        }
                        if (nounit) {
                            x[jx] *= a[col + j];
                        }
                    }
                }
            }
        }
        else {
            if (upper) {
                // x := A^T * x, upper: rows from bottom to top
                for (int j = n - 1, jx = (n - 1) * incx; j >= 0; j--, jx -= incx) {
                    int col = j * lda;
                    T t = x[jx];
                    if (nounit) {
                        t *= a[col + j];
                    }
                    for (int i = j - 1, ix = jx - incx; i >= 0; i--, ix -= incx) {
                        t += a[col + i] * x[ix];
                    }
                    x[jx] = t;
                }
            }
            else {
                // x := A^T * x, lower: rows from top to bottom
                for (int j = 0, jx = 0; j < n; j++, jx += incx) {
                    int col = j * lda;
                    T t = x[jx];
                    if (nounit) {
                        t *= a[col + j];
                    }
                    for (int i = j + 1, ix = jx + incx; i < n; i++, ix += incx) {
                        t += a[col + i] * x[ix];
                    }
                    x[jx] = t;
                }
            }
        }
    }

    ///** Solve op(A) * x = b in place (x holds b on entry), A n-by-n triangular. */
    template <typename T>
    struct TRSV {

    public:

        TRSV() {}

        void operator()(Triangular uplo, bool transpose, bool diagonal, int n, const T* a, int lda, T* x, int incx);

    };

    template <typename T>
    void TRSV<T>::operator()(Triangular uplo, bool transpose, bool diagonal, int n, const T* a, int lda, T* x, int incx) {
        if (n == 0) {
            return;
        }
        bool upper = uplo == Triangular::UPPER;
        bool nounit = !diagonal;
        bool notrans = !transpose;
        T zero = NUMCPP::CONSTANTS<T>::ZERO;

        if (notrans) {
            if (upper) {
                // back substitution, column-oriented
                for (int j = n - 1, jx = (n - 1) * incx; j >= 0; j--, jx -= incx) {
                    if (x[jx] != zero) {
                        int col = j * lda;
                        if (nounit) {
                            x[jx] /= a[col + j];
                        }
                        T t = x[jx];
                        int ix = jx - incx;
                        for (int i = j - 1; i >= 0; i--, ix -= incx) {
                            x[ix] -= t * a[col + i];
                        }
                    }
                }
            }
            else {
                // forward substitution, column-oriented
                for (int j = 0, jx = 0; j < n; j++, jx += incx) {
                    if (x[jx] != zero) {
                        int col = j * lda;
                        if (nounit) {
                            x[jx] /= a[col + j];
                        }
                        T t = x[jx];
                        int ix = jx + incx;
                        for (int i = j + 1; i < n; i++, ix += incx) {
                            x[ix] -= t * a[col + i];
                        }
                    }
                }
            }
        }
        else {
            if (upper) {
                // solve A^T x = b, A upper: forward over columns
                for (int j = 0, jx = 0; j < n; j++, jx += incx) {
                    int col = j * lda;
                    T t = x[jx];
                    for (int i = 0, ix = 0; i < j; i++, ix += incx) {
                        t -= a[col + i] * x[ix];
                    }
                    if (nounit) {
                        t /= a[col + j];
                    }
                    x[jx] = t;
                }
            }
            else {
                // solve A^T x = b, A lower: backward over columns
                for (int j = n - 1, jx = (n - 1) * incx; j >= 0; j--, jx -= incx) {
                    int col = j * lda;
                    T t = x[jx];
                    for (int i = n - 1, ix = (n - 1) * incx; i > j; i--, ix -= incx) {
                        t -= a[col + i] * x[ix];
                    }
                    if (nounit) {
                        t /= a[col + j];
                    }
                    x[jx] = t;
                }
            }
        }
    }

    // * Symmetric rank-1 update A := alpha * x * x^T + A, where A is n-by-n
    // * symmetric and only the triangle given by uplo ('U' or 'L') is
    // * referenced and updated. Any non-zero increment is accepted for x.
    // *
    // * To be pasted into Blas2 (it uses Blas2's private is(char, char) helper).
    // */
    template <typename T>
    struct SYR {

    public:

        SYR() {}

        void operator()(Triangular uplo, int n, T alpha,  const T* x, int incx, T*A, int lda);

    };

    template <typename T>
    void SYR<T>::operator()(Triangular uplo, int n, T alpha, const T* x, int incx, T* A, int lda) {
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        if (n == 0 || alpha == zero) {
            return;
        }
        bool upper = uplo == Triangular::UPPER;
        int kx = incx > 0 ? 0 : -(n - 1) * incx;
        for (int j = 0, jx = kx; j < n; j++, jx += incx) {
            int jlda = j * lda;
            T xj = x[jx];
            if (xj != zero) {
                T temp = alpha * xj;
                int ix = kx + (upper ? 0 : j * incx);
                int iStart = upper ? 0 : j;
                int iEnd = upper ? j : n - 1;
                for (int i = iStart; i <= iEnd; i++, ix += incx) {
                    A[i + jlda] += x[ix] * temp;
                }
            }
        }
    }

    ///**
    // * y := alpha * A * x + beta * y, where A is n-by-n symmetric and only the
    // * triangle given by uplo ('U' or 'L') is referenced. Any non-zero
    // * increment is accepted for x and y.
    // *
    // * To be pasted into Blas2 (it uses Blas2's private is(char, char) helper).
    // */
    template <typename T>
    struct SYMV {

    public:

        SYMV() {}

        void operator()(Triangular uplo, int n, T alpha, const T*A, int lda, const T* x, int incx, T beta, T* y, int incy);

    };

    template <typename T>
    void SYMV<T>::operator()(Triangular uplo, int n, T alpha, const T* A, int lda, const T* x, int incx, T beta, T* y, int incy) {
        bool upper = uplo == Triangular::UPPER;
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        T one = NUMCPP::CONSTANTS<T>::ONE;
        if (n == 0 || (alpha == zero && beta == one)) {
            return;
        }
        int kx = incx > 0 ? 0 :  - (n - 1) * incx;
        int ky = incy > 0 ? 0 :  - (n - 1) * incy;

        // First form y := beta * y.
        if (beta != one) {
            for (int i = 0, iy=ky; i < n; i++, iy += incy) {
                y[iy] = (beta == zero) ? zero : beta * y[iy];
            }
        }
        if (alpha == zero) {
            return;
        }

        int jx = kx;
        int jy = ky;
        if (upper) {
            for (int j = 0; j < n; j++, jx += incx, jy += incy) {
                int jlda = j * lda;
                T temp1 = alpha * x[jx];
                T temp2 = zero;
                for (int i = 0, ix=kx, iy=ky; i < j; i++, ix += incx, iy += incy) {
                    y[iy] += temp1 * A[ i + j * lda];
                    temp2 += A[i + jlda] * x[ix];
                }
                y[jy] += temp1 *A[j + jlda] + alpha * temp2;
            }
        }
        else {
            for (int j = 0; j < n; j++, jx += incx, jy += incy) {
                int jlda = j * lda;
                T temp1 = alpha * x[jx];
                T temp2 = 0.0;
                y[jy] += temp1 * A[j + jlda];
                for (int i = j + 1, ix=jx, iy=jy; i < n; i++) {
                    ix += incx;
                    iy += incy;
                    y[iy] += temp1 * A[i + jlda];
                    temp2 += A[i + jlda] * x[ix];
                }
                y[jy] += alpha * temp2;
            }
        }
    }
}

#endif