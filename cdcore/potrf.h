#ifndef __lcpp_potrf_h
#define __lcpp_potrf_h

#include "matrix.h"
#include "matrix_0.h"


namespace LCPP {

	template<typename T>
	class POTRF {
	public:

		POTRF() {}

		void operator()(Triangular type, NUMCPP::MatrixView<T> A);

		int lowerCholesky(NUMCPP::MatrixView<T> A);
		int lowerCholesky2(NUMCPP::MatrixView<T> A);
		int upperCholesky(NUMCPP::MatrixView<T> A);

		void ZeroOtherTriangle(Triangular type, NUMCPP::MatrixView<T> A);

	private:

	};

	template<typename T>
	inline void POTRF<T>::operator()(Triangular type, NUMCPP::MatrixView<T> A) {
		if (type == Triangular::LOWER) {
			lowerCholesky(A);
		}
		else {
			upperCholesky(A);
		}
	}

	template<typename T>
	int POTRF<T>::lowerCholesky(NUMCPP::MatrixView<T> A) {
		T* a = A.ptr();
		int n = A.getNrows();
		int lda = A.getColumnIncrement();
		T zero = NUMCPP::CONSTANTS<T>::ZERO;
		T one = NUMCPP::CONSTANTS<T>::ONE;

		for (int j = 0; j < n; j++) {
			int jlda = lda * j;
			T d = a[j + jlda];
			if (!(d > zero)) { // ok for NaN
				return j + 1;
			}
			d = std::sqrt(d);
			a[j + jlda] = d;

			// J column under the diagonal : division by L(j,j)
			for (int i = j + 1; i < n; i++) {
				a[i + jlda] /= d;
			}
			// Update of the remaining block, contiguous acces
			for (int c = j + 1; c < n; c++) {
				int clda = c * lda;
				T ljc = a[c + jlda];
				for (int i = c; i < n; i++) {
					a[i + clda] -= a[i + jlda] * ljc;
				}
			}
		}

		return 0;
	}

	template<typename T>
	int POTRF<T>::lowerCholesky2(NUMCPP::MatrixView<T> A) {
		T* a = A.ptr();
		int n = A.getNrows();
		int lda = A.getColumnIncrement();
		T one = NUMCPP::CONSTANTS<T>::ONE;
		T zero = NUMCPP::CONSTANTS<T>::ZERO;

		NUMCPP::Sequence<T> col = A.column(0);
		for (int j = 0; j < n; j++) {
			T d = col(0);
			if (!(d > zero)) { // ok for NaN
				return j + 1;
			}
			d = std::sqrt(d);
			col(0) = d; //j
			col.begin_shrink().mul(one / d); // j+1 -> n
			// Update of the remaining block, contiguous acces
			NUMCPP::Sequence<T> ncol = col, jcol = col;
			while (!jcol.isEmpty()) {
				T ljc = jcol(0); 
				ncol.slide(lda).addAY(-ljc, jcol);
				ncol.begin_shrink();
				jcol.begin_shrink();
			};
			col.slide(lda); // next column
		}
		return 0;
	}

	template<typename T>
	int POTRF<T>::upperCholesky(NUMCPP::MatrixView<T> A) {

		T* a = A.ptr();
		int n = A.getNrows();
		int lda = A.getColumnIncrement();
		T zero = NUMCPP::CONSTANTS<T>::ZERO;

		for (int j = 0; j < n; j++) {
			T d = a[j + j * lda];
			if (!(d > zero)) {
				return j + 1;
			}
			d = std::sqrt(d);
			a[j + j * lda] = d;

			// Ligne j à droite de la diagonale
			for (int c = j + 1; c < n; c++) {
				a[j + c * lda] /= d;
			}
			// Mise à jour du bloc restant (triangle supérieur)
			for (int c = j + 1; c < n; c++) {
				T ujc = a[j + c * lda];
				for (int r = j + 1; r <= c; r++) {
					a[r + c * lda] -= a[j + r * lda] * ujc;
				}
			}
		}

		return 0;
	}

	template<typename T>
	void POTRF<T>::ZeroOtherTriangle(Triangular type, NUMCPP::MatrixView<T> A) {
		T* a = A.ptr();
		int n = A.getNrows();
		int lda = A.getColumnIncrement();
		T zero = NUMCPP::CONSTANTS<T>::ZERO;
		for (int j = 0; j < n; j++) {
			for (int i = 0; i < n; i++) {
				if ((type == LOWER && i < j) || (type == UPPER && i > j)) {
					a[i + j * lda] = zero;
				}
			}
		}
	}
}

#endif