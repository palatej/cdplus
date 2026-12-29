#ifndef __cdrandom_h
#define __cdrandom_h

#include <stdint.h>

namespace CRND {

	struct Xoschiro128 {

		Xoschiro128(uint64_t seed) {
			uint64_t sm = seed;
			s[0] = splitmix64_next(&sm);
			s[1] = splitmix64_next(&sm);
			if (s[0] == 0 && s[1] == 0) {
				s[0] = 1;
			}
		}


		uint64_t next() {
			const uint64_t s0 = s[0];
			uint64_t s1 = s[1];
			const uint64_t result = s0 + s1;

			s1 ^= s0;
			s[0] = rotl(s0, 55) ^ s1 ^ (s1 << 14); // a, b
			s[1] = rotl(s1, 36);                  // c

			return result;
		}

		double nextDouble() {
			return (next() >> 11) * 0x1.0p-53;
		}

	private:

		static inline uint64_t rotl(const uint64_t x, int k) {
			return (x << k) | (x >> (64 - k));
		}

		static uint64_t splitmix64_next(uint64_t* state) {
			uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
			z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
			z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
			return z ^ (z >> 31);
		}

		uint64_t s[2];

	};

}

#endif