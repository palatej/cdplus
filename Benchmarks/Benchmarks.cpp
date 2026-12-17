// Benchmarks.cpp : définit le point d'entrée de l'application.
//
#include <iostream>
#include <chrono>
#include <ratio>
#include <ctime>
#include <random>

#include "Benchmarks.h"

using namespace std;

int main()
{
	std::random_device rd;
	std::mt19937 mt(rd());
	std::normal_distribution dist;
	const auto start = std::chrono::steady_clock::now();
	long sz = 1000000000;
	double sum = 0;
	for (long u = 0; u < sz; ++u) {
		double x = dist(mt);
		sum += x;
	}
	const auto end = std::chrono::steady_clock::now();
	const auto int_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
	std::cout << int_ms.count() << "  " << sum << std::endl;


}