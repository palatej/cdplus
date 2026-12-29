#ifndef __lcpp_potrs_h
#define __lcpp_potrs_h

#include "matrix.h"
#include "matrix_0.h"


namespace LCPP {

    template<typename T>
    class POTRS {
    public:

        POTRS() {}

        void operator()(Triangular type, int n, int nrhs, const T* A, int lda, T* B, int ldb);

    private:
    };

    /**
     * Équivalent de LAPACK dpotrs.
     * Résout A * X = B, où A = L * L^T (lower = true) ou A = U^T * U (lower = false)
     * a été factorisée par dpotrf. B (n x nrhs) est écrasé par la solution X.
     */
    template <typename T>
    void POTRS<T>::operator()(Triangular type, int n, int nrhs, const T* A, int lda, T* B, int ldb) {

        if (nrhs < 0) throw LCPP::lcpp_exception("POTRS", 1);
        if (ldb < std::max(1, n)) throw LCPP::lcpp_exception("POTRS", 2);

        for (int k = 0; k < nrhs; k++) {
            int jk = k * ldb; // début de la colonne k de B

            if (type == Triangular::LOWER) {
                // 1) L * y = b (substitution avant)
                for (int j = 0; j < n; j++) {
                    int ja = j * lda;
                    double bj = B[jk + j] / A[j + ja];
                    B[jk + j] = bj;
                    for (int i = j + 1; i < n; i++) {
                        B[jk + i] -= bj * A[i + ja];
                    }
                }
                // 2) L^T * x = y (substitution arrière)
                for (int j = n - 1; j >= 0; j--) {
                    double t = B[jk + j];
                    int ja = j * lda;
                    for (int i = j + 1; i < n; i++) {
                        t -= A[i + ja] * B[jk + i];
                    }
                    B[jk + j] = t / A[j + ja];
                }
            }
            else {
                // 1) U^T * y = b (substitution avant)
                for (int j = 0; j < n; j++) {
                    double t = B[jk + j];
                    int ja = j * lda;
                    for (int i = 0; i < j; i++) {
                        t -= A[i + ja] * B[jk + i];
                    }
                    B[jk + j] = t / A[j + ja];
                }
                // 2) U * x = y (substitution arrière)
                for (int j = n - 1; j >= 0; j--) {
                    int ja = j * lda;
                    double bj = B[jk + j] / A[j + ja];
                    B[jk + j] = bj;
                    for (int i = 0; i < j; i++) {
                        B[jk + i] -= bj * A[i + ja];
                    }
                }
            }
        }
    }
}

#endif