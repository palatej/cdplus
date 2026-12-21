#ifndef __cblas_1_h
#define __cblas_1_h

#include <algorithm>
#include "matrix_0.h"

namespace LCPP {

    template <typename T>
    struct IAMAX {
    public:

        IAMAX() {}

        int operator()(int n, const T* x, int incx);

    };

    template<typename T>
    int IAMAX<T>::operator()(int n, const T* x, int incx) {
        if (n < 1 || incx <= 0)
            return -1;
        if (n == 1)
            return 0;
        int iamax = 0;
        T amax = std::abs(x[0]);
        for (int i = 1, idx = 0; i < n; ++i) {
            idx += incx;
            T cur = std::abs(x[idx]);
            if (cur > amax) {
                amax = cur;
                iamax = i;
            }
        }
        return iamax;
    }

    template <typename T>
    class SWAP {

    public:

        SWAP() {}

        void operator()(int n, T* x, int incx, T* y, int incy);

    };

    template<typename T>
    void SWAP<T>::operator()(int n, T* x, int incx, T* y, int incy) {
        if (n <= 0) {
            return;
        }
        int ix = incx >= 0 ? 0 :  (1 - n) * incx;
        int iy = incy >= 0 ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++, ix += incx, iy += incy) {
            double t = x[ix];
            x[ix] = y[iy];
            y[iy] = t;
        }
    }

    template <typename T>
    class ROT {

    public:

        ROT() {}

        void operator()(int n, T* x, int incx, T* y, int incy, T c, T S);

    };

    template<typename T>
    void ROT<T>::operator()(int n, T* x, int incx, T* y, int incy, T c, T s) {
        if (n <= 0) {
            return;
        }
        int ix = incx >= 0 ? 0 : (1 - n) * incx;
        int iy = incy >= 0 ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++, ix += incx, iy += incy) {
            double t = c * x[ix] + s * y[iy];
            y[iy] = c * y[iy] - s * x[ix];
            x[ix] = t;
        }
    }

    template <typename T>
    class SCAL {
    public:

        SCAL() {}

        void operator()(int n, T a, T* x, int incx);

    };

    template <typename T>
    void SCAL<T>::operator()(int n, T alpha, T* x, int incx) {
        if (n <= 0 || incx <= 0) {
            return;
        }
        int ix = 0;
        for (int i = 0; i < n; i++, ix += incx) {
            x[ix] *= alpha;
        }
    }

    template <typename T>
    class COPY {
    public:

        COPY() {}

        void operator()(int n, const T* x, int incx, T* y, int incy);
        void operator()(int n, const T* x, T* y);

    private :

    };

    template <typename T>
    void COPY<T>::operator()(int n, const T* x, int incx, T* y, int incy) {
        if (n <= 0) {
            return;
        }
        int ix = incx >= 0 ? 0 : (1 - n) * incx;
        int iy = incy >= 0 ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++) {
            y[iy] = x[ix];
            ix += incx; iy += incy;
        }
    }

    template <typename T>
    void COPY<T>::operator()(int n, const T* x, T* y) {
        if (n <= 0) {
            return;
        }
        for (int i = 0; i < n; i++) {
            y[i] = x[i];
        }
    }

    template <typename T>
    class AXPY {
    public:

        AXPY() {}

        void operator()(int n, T alpha, const T* x, int incx, T* y, int incy);
        void operator()(int n, T alpha, const T* x, T* y);

    };

    template <typename T>
    void AXPY<T>::operator()(int n,  T alpha, const T* x, int incx, T* y, int incy) {
        if (n <= 0 || alpha == 0.0) {
            return;
        }
        int ix = incx >= 0 ? 0 : (1 - n) * incx;
        int iy = incy >= 0 ? 0 : (1 - n) * incy;
        for (int i = 0; i < n; i++, ix += incx, iy += incy) {
            y[iy] += alpha * x[ix];
        }
    }

    template <typename T>
    void AXPY<T>::operator()(int n, T alpha, const T* x, T* y) {
        if (n <= 0 || alpha == 0.0) {
            return;
        }
        for (int i = 0; i < n; i++) {
            y[i] += alpha * x[i];
        }
    }

    template <typename T>
    class DOT {
    public:

        DOT() {}

        T operator()(int n, const T* x, int incx, T* y, int incy);

        T operator()(int n, const T* x, T* y);

    };

    template <typename T>
    T DOT<T>::operator()(int n, const T* x, int incx, T* y, int incy) {
        T zero=NUMCPP::CONSTANTS<T>::ZERO;
        if (n <= 0) {
            return zero;
        }
        int ix = incx >= 0 ? 0 : (1 - n) * incx;
        int iy = incy >= 0 ? 0 : (1 - n) * incy;
        T sum = zero;
        for (int i = 0; i < n; i++, ix += incx, iy += incy) {
            sum += x[ix] * y[iy];
        }
        return sum;
    }

    template <typename T>
    T DOT<T>::operator()(int n, const T* x, T* y) {
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        if (n <= 0) {
            return zero;
        }
        T sum = zero;
        for (int i = 0; i < n; i++) {
            sum += x[i] * y[i];
        }
        return sum;
    }

    template <typename T>
    struct NRM2 {
    public:

        NRM2() {}

        T operator()(int n, const T* x, int incx);
        T operator()(int n, const T* x);

    };

    template <typename T>
    T NRM2<T>::operator()(int n, const T* x, int incx) {
        T zero=NUMCPP::CONSTANTS<T>::ZERO;
        if (n < 1 || incx <= 0) {
            return zero;
        }
        if (n == 1) {
            return std::abs(x[0]);
        }
        T one=NUMCPP::CONSTANTS<T>::ONE;
        T scale = one;
        T ssq = NUMCPP::CONSTANTS<T>::zero;
        int ix = 0;
        for (int i = 0; i < n; i++, ix += incx) {
            T v = x[ix];
            if (v != zero) {
                T a = std::abs(v);
                if (scale < a) {
                    T r = scale / a;
                    ssq = one + ssq * r * r;
                    scale = a;
                }
                else {
                    double r = a / scale;
                    ssq += r * r;
                }
            }
        }
        return scale * std::sqrt(ssq);
    }

    template <typename T>
    T NRM2<T>::operator()(int n, const T* x) {
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        if (n < 1) {
            return zero;
        }
        if (n == 1) {
            return std::abs(x[0]);
        }
        T one = NUMCPP::CONSTANTS<T>::ONE;
        T scale = one;
        T ssq = NUMCPP::CONSTANTS<T>::zero;
        int ix = 0;
        for (int i = 0; i < n; i++) {
            T v = x[i];
            if (v != zero) {
                T a = std::abs(v);
                if (scale < a) {
                    T r = scale / a;
                    ssq = one + ssq * r * r;
                    scale = a;
                }
                else {
                    double r = a / scale;
                    ssq += r * r;
                }
            }
        }
        return scale * std::sqrt(ssq);
    }

}

#endif
