#ifndef __lcpp_laset_h
#define __lcpp_laset_h

#include "matrix.h"
#include "matrix_0.h"
#include "cblas_3.h"

namespace LCPP {

    /**
     * Translation of LAPACK DLASET: initializes an m-by-n matrix to beta on the
     * diagonal and alpha on the off-diagonals.
     *
     * A(i,j) = A[i + j * lda], 0-based.
     *
     */
    template<typename T>
    class LASET {

    public:
        LASET() {}

        void operator()(Triangular uplo, int m, int n, T alpha, T beta, T* A, int lda);
        void operator()(int m, int n, T alpha, T beta, T* A, int lda);

    private:

    };

    template<typename T>
    void LASET<T>::operator()(Triangular uplo, int m, int n, T alpha, T beta, T* A, int lda) {
        if (uplo == Triangular::UPPER) {
            for (int j = 1; j < n; j++) {
                int lim = std::min(j, m);
                int jlda = j * lda;
                for (int i = 0; i < lim; i++) {
                    A[i + jlda] = alpha;
                }
            }
        }
        else {
            for (int j = 0; j < std::min(m, n); j++) {
                int jlda = j * lda;
                for (int i = j + 1; i < m; i++) {
                    A[i + jlda] = alpha;
                }
            }
        }
        for (int i = 0; i < std::min(m, n); i++) {
            A[i + i * lda] = beta;
        }

    }

    template<typename T>
    void LASET<T>::operator()(int m, int n, T alpha, T beta, T* A, int lda) {
        for (int j = 0; j < n; j++) {
            int jlda = j * lda;
            for (int i = 0; i < m; i++) {
                A[i + jlda] = alpha;
            }
        }
        for (int i = 0; i < std::min(m, n); i++) {
            A[i + i * lda] = beta;
        }

    }
}

#endif