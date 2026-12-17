#ifndef __numcpp_matrix_h
#define __numcpp_matrix_h

#include <iostream>
#include <functional>
#include <random>
#include "sequence.h"

namespace NUMCPP {

	template<typename T>
	class Matrix;

	template <typename T>
	struct MatrixView
	{
		MatrixView(T* data, int lda, int nr, int nc) :
			data(data), lda(lda), nrows(nr), ncols(nc)
		{
		}

		T& operator()(int r, int c)const {
			return data[r + lda * c];
		}

		~MatrixView() {}

		int getNrows() const{
			return nrows;
		}

		int getNcols() const{
			return ncols;
		}

		int getColumnIncrement() const{
			return lda;
		}

		const T* cptr() const{
			return data;
		}

		T* ptr()const {
			return data;
		}

		Sequence<T> row(int row) const {
			return Sequence<T>(data + row, data + row + lda * ncols, lda);
		}

		Sequence<T> column(int col) const {
			int start = col * lda;
			return Sequence<T>(data + start, data + start + nrows);
		}

		Sequence<T> diagonal() const {
			int n = std::min(nrows, ncols), inc = 1 + lda;
			return Sequence<T>(data, data + inc * n, inc);
		}

		Sequence<T> subDiagonal(int pos) const;

		SequenceIterator<T> rowsIterator() const {
			return SequenceIterator<T>(row(-1), nrows, 1);
		}

		SequenceIterator<T> columnsIterator() const{
			return SequenceIterator<T>(column(-1), ncols, lda);
		}

		SequenceIterator<T> reverseRowsIterator() const {
			return SequenceIterator<T>(row(nrows), nrows, -1);
		}

		SequenceIterator<T> reverseColumnsIterator() const {
			return SequenceIterator<T>(column(ncols), ncols, -lda);
		}

		bool isEmpty() const{
			return ncols == 0 || nrows == 0;
		}

		bool isSquare() const{
			return ncols == nrows;
		}

		MatrixView<T> left(int n) const{
			return MatrixView(data, lda, nrows, n);
		}

		MatrixView<T> right(int n) const {
			int nc = ncols - n;
			return MatrixView(data+lda*nc, lda, nrows, n);
		}

		MatrixView<T> top(int n) const{
			return MatrixView(data, lda, n, ncols);
		}

		MatrixView<T> bottom(int n) const{
			int nr = nrows - n;
			return MatrixView(data+nr, lda, n, ncols);
		}

		MatrixView<T> topLeft(int m, int n) const {
			return MatrixView(data, lda, m, n);
		}

		MatrixView<T> bottomRight(int m, int n) const {
			int nc = ncols - n;
			int nr = nrows - n;
			return MatrixView(data + lda * nc+nr, lda, m, n);
		}

		MatrixView<T> extract(int r0, int nr, int c0, int nc)const {
			return MatrixView(data + lda * c0+r0, lda, nr, nc);
		}

		void set(T value) const{
			set(data, lda, nrows, ncols, value);
		}

		MatrixView& bshrink() {
			data += lda + 1;
			nrows--;
			ncols--;
			return *this;
		}

		MatrixView& eshrink() {
			nrows--;
			ncols--;
			return *this;
		}

		MatrixView& next(int nr, int nc) {
			data += ncols * lda+nrows;
			nrows = nr;
			ncols = nc;
			return *this;
		}

		MatrixView& hnext(int nc) {
			data += ncols * lda;
			ncols = nc;
			return *this;
		}

		MatrixView& vnext(int nr) {
			data += nrows;
			nrows = nr;
			return *this;
		}


		template <class Fn>
		void set(Fn fn)const;

		template <class Fn>
		void apply(Fn fn)const;

		template <class Fn>
		void applyAll(Fn fn)const;

		void mul(T value)const {
			mul(data, lda, nrows, ncols, value);
		}

		static void set(T* C, int ldc, int m, int n, T value);

		static void mul(T* C, int ldc, int m, int n, T beta);


		template<typename S>
		friend std::ostream& operator<< (std::ostream& stream, const MatrixView<S>& matrix);

	private:

		T* data;
		int  lda, nrows, ncols;

	};

	template<typename T>
	class Matrix
	{
	public:

		Matrix();
		Matrix(int nr, int nc);

		template<class Fn>
		Matrix(int nr, int nc, Fn fn);

		Matrix(const Matrix<T>& matrix);

		Matrix<T>& operator=(const Matrix<T>& matrix);

		void copy(const Matrix<T>& matrix);

		virtual ~Matrix();

		MatrixView<T> all()const;

		MatrixView<T> extract(int r0, int nr, int c0, int nc)const;

		int getNrows()const {
			return nrows;
		}

		int getNcols()const {
			return ncols;
		}

		T& operator()(int r, int c) const{
			return data[r + nrows * c];
		}

		template<class Fn>
		void set(Fn fn)const {
			MatrixView<T> a = all();
			a.set(fn);
		}
		

		void rand()const;

		Matrix<T>& operator=(T x);

		int size()const;

		Sequence<T> row(int row)const {
			return Sequence<T>(data + row, data + row + nrows * ncols, nrows);
		}

		Sequence<T> column(int col)const {
			int start = col * nrows;
			return Sequence<T>(data + start, data + start + nrows);
		}

		template<typename S>
		friend Matrix<S> transpose(const MatrixView<S>& M);

		template<typename S>
		friend std::ostream& operator<< (std::ostream& stream, const Matrix<S>& matrix);

	private:

		T* pos(int r, int c)const {
			return data + r + c * nrows;
		}

		T* data;
		int nrows, ncols;

		static T* alloc(int nrows, int ncols) {
			int size = nrows * ncols;
			if (size == 0)
				return nullptr;
			else
				return new T[size];
		}

	};

	template<typename T>
	inline Matrix<T>::Matrix() {
		data = nullptr;
		nrows = 0;
		ncols = 0;
	}

	template<typename T>
	inline MatrixView<T> Matrix<T>::all() const {
		return MatrixView<T>(data, nrows, nrows, ncols);
	}

	template<typename T>
	inline MatrixView<T> Matrix<T>::extract(int r0, int nr, int c0, int nc) const {
		return MatrixView<T>(pos(r0, c0), nrows, nr, nc);
	}

	template<typename T>
	Sequence<T> MatrixView<T>::subDiagonal(int pos) const {
		if (pos >= ncols) {
			return Sequence<T>();
		}
		if (-pos >= nrows) {
			return Sequence<T>();
		}
		int beg = 0, inc = 1 + lda;
		int n;
		if (pos > 0) {
			beg += pos * lda;
			n =std::min(nrows, ncols - pos);
		}
		else if (pos < 0) {
			beg -= pos;
			n = std::min(nrows + pos, ncols);
		}
		else {
			n = std::min(nrows, ncols);
		}
		return Sequence<T>(data+beg, data+beg + inc * n, inc);
	}

	template<typename T>
	inline int Matrix<T>::size()const {
		return nrows * ncols;
	}

	template<typename T>
	Matrix<T>::Matrix(int nrows, int ncols)
		:data(alloc(nrows, ncols)), nrows(nrows), ncols(ncols)
	{
	}

	template<typename T>
	template<class Fn>
	Matrix<T>::Matrix(int nrows, int ncols, Fn op) 
		: data(alloc(nrows, ncols)), nrows(nrows), ncols(ncols)
	{
		for (int c = 0, j = 0; c < ncols; ++c) {
			for (int r=0; r<nrows; ++r, ++j)
				data[j]=op(r,c);
		}
	}

	template<typename T>
	Matrix<T>::Matrix(const Matrix<T>& matrix)
		: data(alloc(matrix.nrows, matrix.ncols)), nrows(matrix.nrows), ncols(matrix.ncols)
	{
		int size = ncols * nrows;
		if (size != 0)
			std::memcpy(data, matrix.data, size * sizeof(T));
	}

	template<typename T>
	Matrix<T>& Matrix<T>::operator=(const Matrix<T>& matrix)
	{
		if (this != &matrix) {
			int size = matrix.nrows * matrix.ncols;
			int cursize = nrows * ncols;
			if (size == 0 && nullptr != data) {
				delete[] data;
				data = nullptr;
			}
			else if (cursize == size) {
				std::memcpy(data, matrix.data, size * sizeof(T));
			}
			else {
				delete[] data;
				data = new T[size];
				std::memcpy(data, matrix.data, size * sizeof(T));
			}
			nrows = matrix.nrows;
			ncols = matrix.ncols;
		}
		return *this;
	}

	template<typename T>
	void Matrix<T>::copy(const Matrix<T>& matrix)
	{
		if (this != &matrix) {
			if (nrows != matrix.nrows || ncols != matrix.ncols)
				throw std::exception();
			if (data == nullptr)
				return;
			int size = nrows * ncols;
			std::memcpy(data, matrix.data, size * sizeof(T));
		}
	}

	template<typename T>
	Matrix<T>::~Matrix() {
		if (nullptr != data)
			delete[] data;
	}

	template<>
	inline void Matrix<double>::rand()const {
		std::random_device rd;
		std::mt19937 mt(rd());
		std::uniform_real_distribution<double> dist(1.0, 10.0);
		int sz = size();
		for (int u = 0; u < sz; ++u)
			data[u] = dist(mt);
	}

	template<typename T>
	Matrix<T>& Matrix<T>::operator=(T x)
	{
		int sz = size();
		for (int u = 0; u < sz; ++u)
			data[u] = x;
		return *this;
	}

	template<typename T>
	Matrix<T> transpose(const MatrixView<T>& M)
	{
		int nr = M.getNrows(), nc = M.getNcols();
		Matrix<T> R(nc, nr);
		NUMCPP::SequenceIterator<T> rows = M.rowsIterator();
		T* ptr = R.data;
		while (rows.hasNext()) {
			rows.next().copyTo(ptr);
			ptr += nc;
		}
		return R;
	}


	template<typename T>
	std::ostream& operator<< (std::ostream& stream, const Matrix<T>& matrix) {
		return stream << matrix.all();
	}

	template<typename T>
	std::ostream& operator<< (std::ostream& stream, const MatrixView<T>& matrix) {
		if (!matrix.isEmpty())
			for (int i = 0; i < matrix.nrows; ++i) {
				stream << matrix(i, 0);
				for (int j = 1; j < matrix.ncols; ++j)
					stream << '\t' << matrix(i, j);
				stream << "\n\r";
			}
		return stream;
	}

	template<typename T>
	void MatrixView<T>::set(T* C, int ldc, int m, int n, T value) {
		T* cstart = C;
		T* const end = C + ldc * n;
		while (cstart != end) {
			T* cur = cstart;
			T* const cend = cur + m;
			while (cur != cend)
				*cur++ = value;
			cstart += ldc;
		}
	}

	template<typename T>
	template<class Fn>
	void MatrixView<T>::set(Fn fn)const
	{
		T* cdata = data;
		for (int c = 0; c < ncols; ++c) {
			T* cur = cdata;
			for (int r = 0; r < nrows; ++r)
				*cur++ = fn(r, c);
			cdata += lda;
		}
	}

	template<typename T>
	template<class Fn>
	void MatrixView<T>::apply(Fn fn)const
	{
		T* cdata = data;
		for (int c = 0; c < ncols; ++c) {
			T* cur = cdata;
			for (int r = 0; r < nrows; ++r) {
				cur[r]=fn(r, c, cur[r]);
			}
			cdata += lda;
		}
	}

	template<typename T>
	template<class Fn>
	void MatrixView<T>::applyAll(Fn fn)const
	{
		T* cdata = data;
		for (int c = 0; c < ncols; ++c) {
			T* cur = cdata;
			for (int r = 0; r < nrows; ++r) {
				cur[r] = fn(cur[r]);
			}
			cdata += lda;
		}
	}

	template<typename T>
	void MatrixView<T>::mul(T* C, int lda, int m, int n, T value) {
		if (value == NUMCPP::CONSTANTS<T>::ONE)
			return;
		if (value == NUMCPP::CONSTANTS<T>::ZERO) {
			set(C, lda, m, n, value);
			return;
		}
		T* cstart = C;
		T* const end = C + lda * n;
		while (cstart != end) {
			T* cur = cstart;
			T* const cend = cur + m;
			while (cur != cend)
				*cur++ *= value;
			cstart += lda;
		}
	}

}

#endif
