#ifndef __lcpp_lasr_h
#define __lcpp_lasr_h

#include "matrix.h"
#include "matrix_0.h"
#include "cblas_3.h"

namespace LCPP {

	/**
	 * Translation of LAPACK DLASR restricted to pivot = 'V' (variable pivot, the
	 * plane rotation P(k) acts in plane (k, k+1)), which is the only variant
	 * used by the bidiagonal SVD.
	 *
	 * Applies a sequence of plane rotations to the m-by-n matrix A:
	 *   side = 'L': A := P * A   (P of order m)
	 *   side = 'R': A := A * P^T (P of order n)
	 * where P = P(z-1) * ... * P(2) * P(1) if direct = 'F' (forward), and
	 * P = P(1) * P(2) * ... * P(z-1) if direct = 'B' (backward), z = m or n.
	 * P(k) is the rotation [ c(k) s(k) ; -s(k) c(k) ] in plane (k, k+1).
	 */
	template<typename T>
	class LASR {

	public:
		LASR() {}

		void operator()(Side side, bool forward, int m, int n, T* C, int ldc, T* S, int lds, T* A, int lda);
	private:

	};


	template<typename T>
	void LASR<T>::operator()(Side side, bool forward, int m, int n, T* C, int ldc, T* S, int lds, T* A, int lda) {

	}

}

#endif