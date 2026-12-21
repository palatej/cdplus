#ifndef __lcpp_trtrs_h
#define __lcpp_trtrs_h

#include "matrix.h"
#include "matrix_0.h"
#include "cblas_3.h"

namespace LCPP {

    template <typename T>
    class TRTRS {
    public:

        TRTRS() {}

        int operator()(Triangular uplo, bool transA, bool diagonal, int n, int nrhs, const T* A, int lda, T*B, int ldb);

    };

    template <typename T>
    int TRTRS<T>::operator()(Triangular uplo, bool transA, bool diagonal, int n, int nrhs, const T* A, int lda, T* B, int ldb){
        T zero = NUMCPP::CONSTANTS<T>::ZERO;
        T one = NUMCPP::CONSTANTS<T>::ONE;
        if (n == 0) {
            return 0;
        }
        if (! diagonal) {
            for (int i = 0, ij=0; i < n; i++, ij+=lda+1) {
                if (A[ij] == 0.0) {
                    return i + 1;
                }
            }
        }
        TRSM<T>(Side::Left, uplo, transA, diagonal, n, nrhs, one, A, lda, B, ldb);
        return 0;
    }
}



#endif
