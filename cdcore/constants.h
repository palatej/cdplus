#ifndef __numcpp_constants_h
#define __numcpp_constants_h

#include <algorithm>
#include <numeric>
#include <cmath>
namespace NUMCPP {

    template<typename T>
    struct CONSTANTS {

    public:

        static const T ZERO;

        static const T ONE;

        static const T TWO;

        static const T HALF;

        static const T RADIX;

        static const T SAFE_MIN;

        static const T SAFE_MAX;

        static const T HUGE;

        static const T TINY;

        static const T TSML, TBIG, SSML, SBIG;

    };


    template <>
    inline const double CONSTANTS<double>::ZERO = 0;

    template <>
    inline const double CONSTANTS<double>::ONE = 1;

    template <>
    inline const double CONSTANTS<double>::TWO = 2;

    template <>
    inline const double CONSTANTS<double>::HALF = 0.5;

    template <typename T>
    inline const T CONSTANTS<T>::RADIX = std::numeric_limits<T>::radix;

    template <typename T>
    inline const T CONSTANTS<T>::SAFE_MIN = std::pow<T>(RADIX, std::min(std::numeric_limits<T>::min_exponent - 1,
        1 - std::numeric_limits<T>::max_exponent));

    template <typename T>
    inline const T CONSTANTS<T>::SAFE_MAX = std::pow<T>(RADIX, std::max(std::numeric_limits<T>::max_exponent - 1,
        1 - std::numeric_limits<T>::min_exponent));

    template <typename T>
    inline const T CONSTANTS<T>::TINY = std::numeric_limits<T>::min();

    template <typename T>
    inline const T CONSTANTS<T>::HUGE = std::numeric_limits<T>::max();

    template <>
    inline const double CONSTANTS<double>::TSML = std::pow<double>(RADIX, std::ceil(
        std::numeric_limits<double>::min_exponent - 1) * 0.5);

    template <>
    inline const double CONSTANTS<double>::TBIG = std::pow<double>(RADIX, std::floor(
        std::numeric_limits<double>::max_exponent - std::numeric_limits < double>::digits + 1) * 0.5);

    template <>
    inline const double CONSTANTS<double>::SSML = std::pow<double>(RADIX, -std::floor(
        std::numeric_limits<double>::min_exponent - std::numeric_limits < double>::digits) * 0.5);

    template <>
    inline const double CONSTANTS<double>::SBIG = std::pow<double>(RADIX, -std::ceil(
        std::numeric_limits<double>::max_exponent + std::numeric_limits < double>::digits - 1) * 0.5);

    template <>
    inline const float CONSTANTS<float>::ZERO = 0;

    template <>
    inline const float CONSTANTS<float>::ONE = 1;

    template <>
    inline const float CONSTANTS<float>::TWO = 2;

    template <>
    inline const float CONSTANTS<float>::HALF = 0.5;

    template <>
    inline const long double CONSTANTS<long double>::ZERO = 0;

    template <>
    inline const long double CONSTANTS<long double>::ONE = 1;

    template <>
    inline const long double CONSTANTS<long double>::TWO = 2;

    template <>
    inline const long double CONSTANTS<long double>::HALF = 0.5;
}
#endif
