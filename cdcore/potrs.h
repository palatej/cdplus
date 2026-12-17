#ifndef __lcpp_potrs_h
#define __lcpp_potrs_h

#include "matrix.h"
#include "matrix_0.h"


namespace LCPP {

	template<typename T>
	class POTRS {
	public:

		POTRS() {}

		void operator()(Triangular type, NUMCPP::MatrixView<T> A, NUMCPP::MatrixView<T> B);

		int solveLower(NUMCPP::MatrixView<T> A, NUMCPP::MatrixView<T> B);
		int solveUpper(NUMCPP::MatrixView<T> A, NUMCPP::MatrixView<T> B);

	

	private:
	};

	template<typename T>
	inline void POTRS<T>::operator()(Triangular type, NUMCPP::MatrixView<T> A, NUMCPP::MatrixView<T> B) {
		if (type == Triangular::LOWER) {
			solveLower(A, B);
		}
		else {
			solveUpper(A, B);
		}
	}

	template<typename T>
	int POTRS<T>::solveLower(NUMCPP::MatrixView<T> A, NUMCPP::MatrixView<T> B) {
		return 0;
	}

	template<typename T>
	int POTRS<T>::solveUpper(NUMCPP::MatrixView<T> A, NUMCPP::MatrixView<T> B) {
		return 0;
	}

}

#endif