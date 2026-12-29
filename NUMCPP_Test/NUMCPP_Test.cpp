#include "pch.h"
#include "CppUnitTest.h"
#include <iostream>
#include "cblas_1.h"
#include "sequence.h"


using namespace Microsoft::VisualStudio::CppUnitTestFramework;

namespace NUMCPP_Tests
{
	TEST_CLASS(Sequence)
	{
	public:
		
		TEST_METHOD(TestRandom)
		{
			double* a = new double[100];
			NUMCPP::Sequence<double> A(a, 100, 1);
			A.rand();
			delete[] a;
			float* b = new float[100];
			NUMCPP::Sequence<float> B(b, 100, 1);
			B.rand();
			delete[] b;
		}

		TEST_METHOD(TestIncrement) {
			double* a = new double[100];
			NUMCPP::Sequence<double> A(a, 100, 1);
			A.rand();
			A.reverse().rand();
		}
	};
}
