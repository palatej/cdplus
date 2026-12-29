
#include <iostream>
#include <chrono>
#include <ratio>
#include <ctime>
#include "sequence.h"
#include "arima.h"
#include "getf2.h"
#include "getrs.h"
#include "trtrs.h"

#include "matrix.h"
#include "potrf.h"
#include "potrs.h"
#include "sytrs.h"
#include "sytf2.h"
#include "cdrandom.h"


using namespace NUMCPP;
using namespace CD_STATS;

typedef float REAL;

CONSTANTS<REAL> cnt;
CONSTANTS<double> dcnt;

int main() {

	CRND::Xoschiro128 myRnd(time(NULL));
	double w=myRnd.nextDouble();

	std::cout << w << std::endl;

	int m = 100, n = 100;
	Matrix<double> A(m, n);
	A.rand();

	const auto fn = [](double x) {return x + 1; };

	for (int i = 0; i < 100; ++i) {
		A.all().applyAll(fn);
	}

	REAL a[25] = { 191, 117, 4, 3, 73, 117, 111, 60, -2, 13, 4, 60, 116, -8, -12, 3, -2, -8, 28, 2, 73, 13, -12, 2, 106 };
	REAL b[5] = { 1, 2, 3, 4, 5 };
	int dim = 5;
//	const int K = 10;
	const int K = 1000;

	Matrix<REAL> S(dim, dim, [&](int i, int j) {return a[i + dim * j];}), Q(dim, dim);
	const auto start = std::chrono::steady_clock::now();

	LCPP::POTRF<REAL> potrf;
	for (int i = 0; i < K; ++i) {
		Q.copy(S);
		potrf(LCPP::Triangular::LOWER, Q.all());
	}
	const auto end = std::chrono::steady_clock::now();
	potrf.ZeroOtherTriangle(LCPP::Triangular::LOWER, Q.all());
	const auto int_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
	std::cout << int_ms.count() << std::endl << Q << std::endl;

	const auto start2 = std::chrono::steady_clock::now();
	for (int i = 0; i < K; ++i) {
		Q.copy(S);
		potrf.lowerCholesky2(Q.all());
	}
	const auto end2 = std::chrono::steady_clock::now();
	potrf.ZeroOtherTriangle(LCPP::Triangular::LOWER, Q.all());
	const auto int_ms2 = std::chrono::duration_cast<std::chrono::milliseconds>(end2 - start2);
	std::cout << int_ms2.count() << std::endl << Q << std::endl;

	REAL* px = new REAL[100];
	NUMCPP::Sequence<REAL> x(px, 100, 1);
	REAL* py = new REAL[100];
	NUMCPP::Sequence<REAL> y(py, 100, 1);
	x.rand();
	const auto start3 = std::chrono::steady_clock::now();
	LCPP::COPY<REAL> copy;
	LCPP::AXPY<REAL> axpy;
	for (int i = 0; i < K; ++i) {
		copy(x.length(), x.cstart(), y.start());
		axpy(x.length(), (REAL) 1.1, x.cstart(), y.start());
		axpy(x.length(), (REAL) - 1.1, x.cstart(), y.start());
	}
	const auto end3 = std::chrono::steady_clock::now();
	const auto int_ms3 = std::chrono::duration_cast<std::chrono::milliseconds>(end3 - start3);
	std::cout << int_ms3.count()  << std::endl;
	delete[] px;
	delete[] py;

	LCPP::GEMV<REAL> gemv;
	LCPP::GER<REAL> ger;
	LCPP::TRMV<REAL> trmv;
	LCPP::TRSV<REAL> trsv;
	LCPP::SYR<REAL> syr;
	LCPP::SYMV<REAL> symv;
	LCPP::TRSM<REAL> trsm;
	LCPP::TRMM<REAL> trmm;
	LCPP::GEMM<REAL> gemm;
	LCPP::TRTRS<REAL> trtrs;
	LCPP::POTRS<REAL> potrs;
	LCPP::SYTRS<REAL> sytrs;
	LCPP::SYTF2<REAL> sytf2;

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
	return 0;
}

