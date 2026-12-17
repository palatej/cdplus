
#include <iostream>
#include <chrono>
#include <ratio>
#include <ctime>
#include "sequence.h"
#include "arima.h"
#include "getf2.h"
#include "getrs.h"

#include "matrix.h"
#include "potrf.h"

using namespace NUMCPP;
using namespace CD_STATS;

CONSTANTS<double> cnt;

int main() {

	int m = 100, n = 100;
	Matrix<double> A(m, n);
	A.rand();

	const auto fn = [](double x) {return x + 1; };

	for (int i = 0; i < 100; ++i) {
		A.all().applyAll(fn);
	}

	double a[9] = { 4, 12, -16, 12, 37, -43, -16, -43, 98 };
	double b[3] = { 1, 2, 3 };

	Matrix<double> S(3, 3, [&](int i, int j) {return a[i + 3 * j];}), Q(3, 3);
	const auto start = std::chrono::steady_clock::now();

	LCPP::POTRF<double> potrf;
	for (int i = 0; i < 1000000000; ++i) {
		Q.copy(S);
		potrf(LCPP::Triangular::LOWER, Q.all());
	}
	const auto end = std::chrono::steady_clock::now();
	potrf(LCPP::Triangular::LOWER, S.all());
	potrf.ZeroOtherTriangle(LCPP::Triangular::LOWER, S.all());
	const auto int_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
	std::cout << int_ms.count() << std::endl << S << Q << std::endl;
}


int main2() {

	double ar[4] = { 1, 0, 0,-.3 };
	double ma[3] = { 1,-.2,.1 };

	DataBlock<double> all(10);
	all.rand();

	Polynomial AR(3, ar);
	Polynomial MA(2, ma);

	Arima arima(AR, AR, AR, 1);
	Polynomial par = arima.getAr();

	par += 0;
	Polynomial par2 = par - 0;

	std::cout << par << std::endl;
	//std::cout << par.evaluateAtFrequency(45.123);

	const auto start = std::chrono::steady_clock::now();
	std::complex s(0.0);
	for (int i = 1; i < 1000000; ++i)
		s += par.evaluateAtFrequency(1000.0 / i);

	const auto end = std::chrono::steady_clock::now();
	const auto int_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
	std::cout << int_ms.count() << "  " << std::endl;

	double* x = new double[20];

	par.rationalFunctionExpansion(MA, 20, x);
	//for (int i = 0; i < 20; ++i) {
	//	std::cout << x[i] << std::endl;
	//}
	delete[] x;

	LCPP::GETF2<double> getf2;
	int m = 10, n = 20;
	Matrix<double> A(m, n);
	A.rand();

	MatrixView<double> a = A.all();
	int* piv = new int[m];
	const auto start2 = std::chrono::steady_clock::now();
	getf2(m, n, &a(0, 0), m, piv);
	const auto end2 = std::chrono::steady_clock::now();
	const auto int_ms2 = std::chrono::duration_cast<std::chrono::milliseconds>(end2 - start2);
	std::cout << int_ms2.count() << "  " << std::endl;

	//for (int i = 0; i < m; ++i) {
	//	std::cout << piv[i] << std::endl;
	//}
	delete[]piv;
	std::cout << getf2.info() << std::endl;
	//	std::cout << A;
	LCPP::GETRS<double> getrs;
	LCPP::TRSM<double> trsm;


	A = Matrix<double>(m, m);
	A.rand();

	Matrix<double>B(m, m / 2);
	B.rand();
	//piv = new int[m];
	//getrs(false, m, m / 2, A.all().cptr(), m, piv, B.all().ptr(), m);
	//delete[] piv;

	Matrix<double> K(4, 4, [](int r, int c) {
		return r * r + c * c * c + 1;
		});

	B = Matrix<double>(4, 2, [](int r, int c) {
		return r + c + 1;
		});

	std::cout << K;
	Matrix<double> C = B;
	trsm(LCPP::Side::LEFT, LCPP::Triangular::LOWER, true, true, 4, 2, 1, K.all().cptr(), 4, C.all().ptr(), 4);
	std::cout << C;
	C = B;
	trsm(LCPP::Side::LEFT, LCPP::Triangular::LOWER, true, false, 4, 2, 1, K.all().cptr(), 4, C.all().ptr(), 4);
	std::cout << C;
	C = B;
	trsm(LCPP::Side::LEFT, LCPP::Triangular::UPPER, true, true, 4, 2, 1, K.all().cptr(), 4, C.all().ptr(), 4);
	std::cout << C;
	C = B;
	trsm(LCPP::Side::LEFT, LCPP::Triangular::UPPER, true, false, 4, 2, 1, K.all().cptr(), 4, C.all().ptr(), 4);
	std::cout << C;
	C = B;

	m = 100;
	A = Matrix<double>(m, m);
	A.rand();

	B = Matrix<double>(m, m / 2);
	B.rand();

	const auto start3 = std::chrono::steady_clock::now();
	for (int i = 0; i < 1000000; ++i) {
		C = B;
		trsm(LCPP::Side::LEFT, LCPP::Triangular::LOWER, false, false, 4, 2, 1, K.all().cptr(), 4, C.all().ptr(), 4);
	}
	const auto end3 = std::chrono::steady_clock::now();
	const auto int_ms3 = std::chrono::duration_cast<std::chrono::milliseconds>(end3 - start3);
	std::cout << int_ms3.count() << "  " << std::endl;

}

