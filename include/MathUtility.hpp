#pragma once

//#include <print>
#include <cmath>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <bit>


struct GFConfig {
	static constexpr int v = 4;
	static constexpr int n = 15;
	static constexpr int N = 131;
	static constexpr int M = 132;
	static constexpr uint32_t ord_GF = 1 << n;
	static constexpr uint32_t GF_poly = (1 << n) | (1 << 1) | 1; // x^15 + x + 1
};	

	using GFElem = uint16_t;


	constexpr GFElem gf_mul(GFElem a, GFElem b) noexcept {

		GFElem res = 0;

		for (int i = 0; i < GFConfig::n; i++) {

			//		std::println("a: {:b}, b: {:b}, res: {:b}", a, b, res);

			if (b & 1) res ^= a;

			a <<= 1;
			b >>= 1;

			bool carry = a & GFConfig::ord_GF;
			if (carry) a ^= GFConfig::GF_poly;

		}

		return res;
	}


	constexpr GFElem gf_pow(GFElem base, uint32_t exp) noexcept {

		GFElem res = 1;
		while (exp) {

			//		std::println("\n base: {:b}, exp: {:b}, resul: {:b}", base, exp, res);

			if (exp & 1) res = gf_mul(res, base);

			//		std::println("mull");

			base = gf_mul(base, base);
			exp >>= 1;

		}

		return res;
	}
