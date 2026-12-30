#ifndef __lcpp_lacpy_h
#define __lcpp_lacpy_h

#include "matrix.h"
#include "matrix_0.h"
#include "cblas_3.h"

namespace LCPP {

	template<typename T>
	class LACPY {

	public:
		LACPY() {}

        void operator()(Triangular uplo, int m, int n, const T* A, int lda, T* B, int lbd);
        void operator()(int m, int n, const T* A, int lda, T* B, int lbd);

	private:

	};

    template<typename T>
    void LACPY<T>::operator()(Triangular uplo, int m, int n, const T* A, int lda, T* B, int lbd) {
        if (uplo == Triangular::UPPER) {
            for (int j = 0; j < n; j++) {
                int lim = std::min(j + 1, m);
                int jldb = j * ldb, jlda = j * lda;
                for (int i = 0; i < lim; i++) {
                    B[i + jldb] = A[i + jlda];
                }
            }
        }
        else {
            for (int j = 0; j < n; j++) {
                int jldb = j * ldb, jlda = j * lda;
                B[i + jldb] = A[i + jlda];
            }
        }
    }

    template<typename T>
    void LACPY<T>::operator()(int m, int n, const T* A, int lda, T* B, int lbd) {
        for (int j = 0; j < n; j++) {
            int jldb = j * ldb, jlda = j * lda;
            for (int i = 0; i < m; i++) {
                B[i + jldb] = A[i + jlda];
            }
        }
    }

 }

#endif