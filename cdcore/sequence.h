#ifndef __sequence_h
#define __sequence_h

#include <iostream>
#include <functional>
#include <algorithm>
#include <random>
#include <stdexcept>
#include <iterator>
#include <cstddef>  
#include "constants.h"

namespace NUMCPP {

    enum Fill {
        None, Sum, NegSum, Zero
    };


    /// <summary>
    /// Sequence of elements of type T that cannot be modified
    /// To be noted that the sequence itself can be modified (not its items)
    /// </summary>
    /// <typeparam name="T"></typeparam>
    template <typename T>
    struct Sequence
    {
         struct ConstIterator {

            using iterator_category = std::input_iterator_tag;
            using difference_type = std::ptrdiff_t;
            using value_type = T;
            using pointer = const T*;
            using reference = const T&;

            ConstIterator(pointer ptr, int inc) :mPtr(ptr), mInc(inc) {}

            pointer operator->()const {
                return mPtr;
            }

            reference operator*()const {
                return *mPtr;
            }

            //++T
            ConstIterator& operator++() {
                mPtr += mInc;
                return *this;
            }

            //T++
            ConstIterator operator++(int) {
                ConstIterator tmp = *this;
                mPtr += mInc;
                return tmp;
            }

            friend bool operator==(const ConstIterator& l, const ConstIterator& r) {
                return l.mPtr == r.mPtr;
            }

            friend bool operator!=(const ConstIterator& l, const ConstIterator& r) {
                return l.mPtr != r.mPtr;
            }

        private:

            pointer mPtr;
            int mInc;
        };


        struct Iterator {

            using iterator_category = std::forward_iterator_tag;
            using difference_type = std::ptrdiff_t;
            using value_type = T;
            using pointer = T*;
            using reference = T&;


            Iterator(pointer ptr, int inc) :mPtr(ptr), mInc(inc) {}

            pointer operator->()const {
                return mPtr;
            }

            reference operator*()const {
                return *mPtr;
            }

            //++T
            Iterator& operator++() {
                mPtr += mInc;
                return *this;
            }

            //T++
            Iterator operator++(int) {
                Iterator tmp = *this;
                mPtr += mInc;
                return tmp;
            }

            friend bool operator==(const Iterator& l, const Iterator& r) {
                return l.mPtr == r.mPtr;
            }

            friend bool operator!=(const Iterator& l, const Iterator& r) {
                return l.mPtr != r.mPtr;
            }

        private:

            pointer mPtr;
            int mInc;
        };


        Sequence() :data(nullptr), inc(0), n(0) {

        }

        Sequence(T* p0, int n, int inc) :data(p0), n(n), inc(inc) {
        }

        Sequence(T* p0, int n) :data(p0), n(n), inc(1) {
        }

        bool isEmpty() const {
            return n == 0;
        }

        Iterator begin()const {
            return Iterator(data, inc);
        }

        Iterator end()const {
            return Iterator(data + inc * n, inc);
        }

        ConstIterator cbegin() const {
            return ConstIterator(data, inc);
        }

        ConstIterator cend() const {
            return ConstIterator(data + inc * n, inc);
        }

        Sequence<T> left(int n)const {
            return Sequence<T>(data, n, inc);
        }

        Sequence<T> right(int n)const {

            return Sequence<T>(data + inc * (n - n), n, inc);
        }

        Sequence<T> drop(int nl, int nr)const {
            int nc = nl + nr;
            if (nc >= n)
                return Sequence();
            return Sequence<T>(data + inc * nl, n - nc, inc);
        }

        Sequence<T> extend(int nl, int nr)const {
            return drop(-nl, -nr);
        }

        Sequence<T> extract(int start, int n)const {
            int nc = start + n;
            if (nc >= n)
                return Sequence();
            return Sequence<T>(data + inc * start, n, inc);
        }

        Sequence<T> reverse() const {
            return Sequence<T>(data + (n - 1) * inc, n, -inc);
        }

        T& operator()(int idx)const {
            return *(data + idx * inc);
        }

        void copy(Sequence<T> src)const;

        T dot(Sequence<T> src)const;

        void rand()const;

        int length() const {
            return n;
        }

        int increment() const {
            return inc;
        }

        T* start()const {
            return data;
        }

        const T* cstart() const {
            return data;
        }

        void copyTo(T* buffer)const;

        void mul(T value) const;

        void div(T value, bool fast = true) const;

        void add(T value)const;

        const Sequence<T>& operator +=(T value)const {
            add(value);
            return *this;
        }

        const Sequence<T>& operator -=(T value)const {
            add(-value);
            return *this;
        }

        const Sequence<T>& operator *=(T value)const {
            mul(value);
            return *this;
        }

        const Sequence<T>& operator /=(T value)const {
            div(value);
            return *this;
        }

        void addAY(T a, Sequence<T> Y)const;

        void set(T value)const;

        void chs()const;

        T asum()const;

        T sum()const;

        T ssq()const;

        int imax()const;

        T max()const;

        int imin()const;

        T min()const;

        template <class Fn>
        T accumulate(Fn fn)const;

        Sequence<T>& slide(int del);

        Sequence<T>& begin_expand() {
            data -= inc;
            ++n;
            return *this;
        }

        Sequence<T>& end_expand() {
            ++n;
            return *this;
        }

        Sequence<T>& begin_shrink() {
            data += inc;
            --n;
            return *this;
        }

        Sequence<T>& end_shrink() {
            --n;
            return *this;
        }

        Sequence<T>& shrink(int nbeg, int nend) {
            data += inc * nbeg;
            n -= nbeg + nend;
            return *this;
        }

        Sequence<T>& move(int n) {
            data += inc * n;
            return *this;
        }

        Sequence<T>& next(int n) {
            data += inc * n;
            n = n;
            return *this;
        }

        Sequence<T>& previous(int n) {
            data -= inc * n;
            n = n;
            return *this;
        }

        void swap(Sequence<T> other)const;

        template <class Fn>
        void apply(Fn fn)const;

        template<typename S>
        friend std::ostream& operator<< (std::ostream& stream, Sequence<S> seq);

        static void mul(int n, T value, T* x, int incx);

        static void add(int n, T value, T* x, int incx);

        static void set(int n, T value, T* x, int incx);

    private:

        T* data;
        int n;
        int inc;
    };


    template <typename T>
    inline Sequence<T>& Sequence<T>::slide(int del) {
        data += del;
        return *this;
    }

    template <typename T>
    struct SequenceIterator {

        SequenceIterator(const Sequence<T>& start, int niter, int inc)
            :m_data(start), m_end(niter), m_inc(inc), m_pos(0) {
        }

        bool hasNext()const {
            return m_pos < m_end;
        }

        Sequence<T> next() {
            m_pos++;
            m_data.slide(m_inc);
            return m_data;
        }

        void reset(int newpos) {
            int del = m_pos - newpos;
            if (del != 0) {
                del *= m_inc;
                m_data.slide(-del);
                m_pos = newpos;
            }
        }

        void begin() {
            reset(0);
        }

    private:

        Sequence<T> m_data;
        int m_end, m_inc, m_pos;

    };


    template <typename T>
    class DataBlock
    {
    public:

        DataBlock() {
            m_data = NULL;
            m_size = 0;
        }

        DataBlock(int n) {
            m_data = new T[n];
            m_size = n;
        }

        DataBlock(int n, T x);

        DataBlock(int n, T* px);

        DataBlock(int n, std::function<T(int)> fn);

        DataBlock(const DataBlock<T>& x);

        DataBlock(const Sequence<T>& x);

        DataBlock<T>& operator=(const DataBlock<T>& x);

        Sequence<T> all() {
            return Sequence<T>(m_data, m_size);
        }

        int length() {
            return m_size;
        }

        T& operator()(int idx) {
            return m_data[idx];
        }

        void rand();

        virtual ~DataBlock();

        template<typename S>
        friend std::ostream& operator<< (std::ostream& stream, DataBlock<S>& seq);


    private:

        T* m_data;
        int m_size;
    };

    template<typename T>
    DataBlock<T>::DataBlock(int n, T* px) {
        m_data = new T[n];
        m_size = n;
        for (int u = 0; u < m_size; ++u) {
            m_data[u] = px[u];
        }
    }

    template<typename T>
    DataBlock<T>::DataBlock(int n, T x) {
        m_data = new T[n];
        m_size = n;
        for (int u = 0; u < m_size; ++u) {
            m_data[u] = x;
        }
    }

    template<typename T>
    DataBlock<T>::DataBlock(int n, std::function<T(int)> fn) {
        m_data = new T[n];
        m_size = n;
        for (int u = 0; u < m_size; ++u) {
            m_data[u] = fn(u);
        }
    }

    template<typename T>
    DataBlock<T>::DataBlock(const DataBlock<T>& x) {
        m_data = new T[x.m_size];
        m_size = x.m_size;
        for (int u = 0; u < m_size; ++u) {
            m_data[u] = x.m_data[u];
        }
    }

    template<typename T>
    DataBlock<T>::DataBlock(const Sequence<T>& x) {
        m_size = x.length();
        m_data = new T[m_size];
        auto cur = x.cbegin();
        auto end = x.cend();
        int i = 0;
        while (cur != end) {
            m_data[i] = *cur++;
        }
    }

    template<typename T>
    DataBlock<T>& DataBlock<T>::operator=(const DataBlock<T>& x) {
        if (this != &x) {
            delete[] m_data;
            m_data = new T[x.m_size];
            m_size = x.m_size;
            for (int u = 0; u < m_size; ++u) {
                m_data[u] = x.m_data[u];
            }
        }
        return *this;
    }


    template<typename T>
    DataBlock<T>::~DataBlock() {
        delete[] m_data;
    }

    template<typename T>
    inline void Sequence<T>::copy(Sequence<T> src)const
    {
        if (n == 0)
            return;
        T* x = data;
        T* y = src.data;
        T* const e = x + inc * n;
        int yinc = src.inc;
        while (x != e) {
            *x = *y;
            y += yinc;
            x += inc;
        }
    }

    template<typename T>
    inline void Sequence<T>::swap(Sequence<T> other)const {
        if (n == 0)
            return;
        T* x = data;
        T* y = other.data;
        T* const e = x + inc * n;
        int oinc = other.inc;
        while (x != e) {
            T tmp = *x;
            *x = *y;
            *y = tmp;
            y += oinc;
            x += inc;
        }
    }

    template<typename T>
    void NUMCPP::Sequence<T>::copyTo(T* buffer) const {
        if (n == 0)
            return;
        T* x = data;
        T* const e = x + inc * n;
        while (x != e) {
            *buffer++ = *x;
            x += inc;
        }
    }


    template<typename T>
    std::ostream& operator<< (std::ostream& stream, DataBlock<T>& data) {
        return stream << data.all();
    }


    template<>
    inline void Sequence<double>::rand() const {
        std::random_device rd;
        std::mt19937 mt(rd());
        std::uniform_real_distribution<double> dist(0, 1);
        double* x = data, * const e = x + inc * n;
        while (e != x) {
            *x = dist(mt);
            x += inc;
        }
    }

    template<>
    inline void Sequence<long double>::rand() const {
        std::random_device rd;
        std::mt19937 mt(rd());
        std::uniform_real_distribution<long double> dist(0, 1);
        long double* x = data, * const e = x + inc * n;
        while (e != x) {
            *x = dist(mt);
            x += inc;
        }
    }
    
    template<>
    inline void Sequence<float>::rand() const {
        std::random_device rd;
        std::mt19937 mt(rd());
        std::uniform_real_distribution<float> dist(0, 1);
        float* x = data, * const e = x + inc * n;
        while (e != x) {
            *x = dist(mt);
            x += inc;
        }
    }

    template<>
    inline void DataBlock<double>::rand() {
        all().rand();
    }

    template<typename T>
    void Sequence<T>::mul(int n, T value, T* x, int incx) {
        if (value == NUMCPP::CONSTANTS<T>::ONE)
            return;
        if (value == NUMCPP::CONSTANTS<T>::ZERO) {
            set(n, value, x, incx);
            return;
        }
        int imax = incx * n;
        for (int i = 0; i != imax; i += incx)
            x[i] *= value;
    }

    template<typename T>
    void Sequence<T>::mul(T value)const {
        if (value == NUMCPP::CONSTANTS<T>::ONE)
            return;
        if (value == NUMCPP::CONSTANTS<T>::ZERO) {
            set(value);
            return;
        }
        T* x = data, * const e = x + inc * n;
        while (e != x) {
            *x *= value;
            x += inc;
        }
    }

    template<typename T>
    void Sequence<T>::add(T value)const {
        if (value == NUMCPP::CONSTANTS<T>::ZERO)
            return;
        T* x = data, * const e = x + inc * n;
        while (e != x) {
            *x += value;
            x += inc;
        }
    }

    template<typename T>
    void Sequence<T>::add(int n, T value, T* x, int incx) {
        if (value == NUMCPP::CONSTANTS<T>::ZERO)
            return;
        int imax = incx * n;
        for (int i = 0; i != imax; i += incx)
            x[i] += value;
    }

    template<typename T>
    void Sequence<T>::set(int n, T value, T* x, int incx) {
        int imax = incx * n;
        for (int i = 0; i != imax; i += incx)
            x[i] = value;
    }

    template<typename T>
    void Sequence<T>::set(T value)const {
        int imax = inc * n;
        for (int i = 0; i != imax; i += inc)
            data[i] = value;
    }

    template<typename T>
    void Sequence<T>::addAY(T a, Sequence<T> Y) const {
        if (a == NUMCPP::CONSTANTS<T>::ZERO)
            return;
        int imax = inc * n;
        for (int i = 0, j = 0; i != imax; i += inc, j += Y.inc) {
            data[i] += a * Y.data[j];
        }
    }
    

    template<typename T>
    inline T Sequence<T>::asum()const {
        return accumulate([](T s, T cur) {return s + std::abs(cur); });
    }

    template<typename T>
    inline T Sequence<T>::sum()const {
        T s = NUMCPP::CONSTANTS<T>::ZERO;
        int imax = inc * n;
        for (int i = 0; i != imax; i += inc) {
            s += data[i];
        }
        return s;
    }

    template<typename T>
    T Sequence<T>::ssq()const {
        T s = NUMCPP::CONSTANTS<T>::ZERO;
        int imax = inc * n;
        for (int i = 0; i != imax; i += inc) {
            T cur = data[i];
            s += cur * cur;
        }
        return s;
    }

    template<typename T>
    T Sequence<T>::dot(Sequence<T> Y)const {
        T s = NUMCPP::CONSTANTS<T>::ZERO;
        T* x = data, * y = Y.data, * const e = x + inc * n;
        while (e != x) {
            s += *x * *y;
            x += inc;
            y += Y.inc;
        }
        return s;
    }

    template<typename T>
    template<class Fn>
    T Sequence<T>::accumulate(Fn fn) const {
        T s = NUMCPP::CONSTANTS<T>::ZERO;
        int incx = inc;
        T* x = data, * const e = x + incx * n;
        while (e != x) {
            s = fn(s, *x);
            x += incx;
        }
        return s;
    }

    template<typename T>
    void Sequence<T>::div(T value, bool fast)const {
        T one = NUMCPP::CONSTANTS<T>::ONE;
        if (one == value)
            return;
        int incx = inc;
        T* x = data, * const e = x + incx * n;
        if (fast) {
            T inv = one / value;
            while (e != x) {
                *x *= inv;
                x += incx;
            }
        }
        else
            while (e != x) {
                *x /= value;
                x += incx;
            }
    }

    template<typename T>
    template<class Fn>
    void Sequence<T>::apply(Fn fn)const {
        int imax = inc * n;
        for (int i = 0; i != imax; i += inc) {
            data[i] = fn(data[i]);
        }
    }

    template<typename T>
    void Sequence<T>::chs() const {
        int imax = inc * n;
        for (int i = 0; i != imax; i += inc) {
            data[i] = -data[i];
        }
    }

    template<typename T>
    int Sequence<T>::imax() const {
        if (isEmpty())
            return -1;
        if (n == 1)
            return 0;
        int nmax = inc * n;
        T cmax = data[0];
        int imax = 0;
        for (int i = 1; i != nmax; i += inc) {
            T cur = data[i];
            if (cur > cmax) {
                cmax = cur;
                imax = i;
            }
        }
        return imax;
    }

    template<typename T>
    T Sequence<T>::max() const {
        if (isEmpty())
            return NUMCPP::CONSTANTS<T>::ZERO;
        if (n == 1)
            return data[0];
        int nmax = inc * n;
        T cmax = data[0];
        for (int i = 1; i != nmax; i += inc) {
            T cur = data[i];
            if (cur > cmax) {
                cmax = cur;
            }
        }
        return cmax;
    }

    template<typename T>
    int Sequence<T>::imin() const {
        if (isEmpty())
            return -1;
        if (n == 1)
            return 0;
        int nmax = inc * n;
        T cmin = data[0];
        int imin = 0;
        for (int i = 1; i != nmax; i += inc) {
            T cur = data[i];
            if (cur > cmin) {
                cmin = cur;
                imin = i;
            }
        }
        return imin;
    }

    template<typename T>
    T Sequence<T>::min() const {
        if (isEmpty())
            return NUMCPP::CONSTANTS<T>::ZERO;
        if (n == 1)
            return data[0];
        int nmax = inc * n;
        T cmin = data[0];
        for (int i = 1; i != nmax; i += inc) {
            T cur = data[i];
            if (cur < cmin) {
                cmin = cur;
            }
        }
        return cmin;
    }

    template<typename T>
    std::ostream& operator<< (std::ostream& stream, Sequence<T> seq) {
        if (seq.isEmpty())
            return stream;
        auto p = seq.cbegin(), e = seq.cend();
        stream << *p++;
        while (p != e)
            stream << '\t' << *p++;
        return stream;
    }


}
#endif
