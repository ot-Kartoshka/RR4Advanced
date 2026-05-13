#include <print>
//#include <string_view>
#include <bit>

#include "./include/MathUtility.hpp"

static std::vector <GFElem> table_F(GFConfig::ord_GF);

std::string poly_print(uint32_t poly) {
	
	if (poly == 0) return "0";

	std::string p = "";
	p.reserve(64);

	bool first = true;

	for (int i = 31; i >= 0; --i) {
		if ((poly & (1U << i)) != 0) {

			if (!first) {
				p += " + ";
			}
			first = false;

			if (i > 1) {
				p += std::format("x^{}", i);
			}

			else if (i == 1) {
				p += "x";
			}
			else {
				p += "1";
			}
		}
	}
	
	return p;

}

int disbalanced_bit() {

	std::println("		Біт | Одиниці (Вага) |  Нулі   | Дисбаланс | Висновок ");
	std::println("		------------------------------------------------------");

	int max_disbalanced = 0;

	for (int bit = 0; bit < GFConfig::n; ++bit) {
		int weight = 0;
		//int zeros = 0;

		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {
			if ((table_F[x] >> bit) & 1) {
				weight++;
			}
			/*else {
				zeros++;
			}*/
		}

		int zeros = GFConfig::ord_GF - weight;
		int disbalance = std::abs(zeros - weight);

		if (disbalance > max_disbalanced) {
			max_disbalanced = disbalance;
		}

		std::println("		{:2}  | {:14} | {:7} | {:9} | {}", bit, weight, zeros, disbalance, disbalance == 0 ? "Balanced" : "Unbalanced");
	}

	std::println("		------------------------------------------------------");

	return max_disbalanced;
}


int deg() {

	std::println("		Біт | Алгебраїчний степінь (deg)");
	std::println("		----------------------------------");

	int deg = 0; 

	for (int bit = 0; bit < GFConfig::n; ++bit) {

		std::vector<uint8_t> A(GFConfig::ord_GF);
		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) A[x] = (table_F[x] >> bit) & 1;


		for (int i = 0; i < GFConfig::n; ++i) {
			for (uint32_t j = 0; j < GFConfig::ord_GF; ++j) {
				if (j & (1U << i)) A[j] ^= A[j ^ (1U << i)];
			}
		}

		int deg_for_bit = 0;
		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {
			if (A[x] == 1) {
				int current_deg = std::popcount(x);
				if (current_deg > deg_for_bit) deg_for_bit = current_deg;
			}
		}

		if (deg_for_bit > deg) deg = deg_for_bit;

		std::println("		{:2}  | {:15}", bit, deg_for_bit);
	}

	std::println("		----------------------------------");

	return deg;
}


void FWAT(std::vector<int>& W) {

	for (int i = 0; i < GFConfig::n; ++i) {
		for (uint32_t j = 0; j < GFConfig::ord_GF; ++j) {
			if (j & (1U << i)) {
				int u0_index = j ^ (1U << i);
				int u0 = W[u0_index];
				int u1 = W[j];

				W[u0_index] = u0 + u1;
				W[j] = u0 - u1;
			}
		}
	}
}


int nonlinearity(){

	std::println("		Біт | Нелінійність (NL)");
	std::println("		----------------------------------");

	int min_NL = GFConfig::ord_GF;

	for (int bit = 0; bit < GFConfig::n; ++bit) {

		std::vector<int> W(GFConfig::ord_GF);

		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {

			int f_x = (table_F[x] >> bit) & 1;
			W[x] = (f_x == 0) ? 1 : -1;

		}

		FWAT(W);

		int max_W = 0;

		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {
			int current_abs = std::abs(W[x]);
			if (current_abs > max_W) {
				max_W = current_abs;
			}
		}

		int NL = (1 << (GFConfig::n - 1)) - (max_W / 2);

		if (NL < min_NL) min_NL = NL;

		std::println("		{:2}  | {:15}", bit, NL);

	}

	std::println("		----------------------------------");

	return min_NL;

}


int correlation_immunity() {

	std::println("		Біт | Кор. імунітет (CI)");
	std::println("		----------------------------------");

	int min_ci = GFConfig::n;

	for (int bit = 0; bit < GFConfig::n; ++bit) {

		std::vector<int> W(GFConfig::ord_GF);

		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {
			int f_x = (table_F[x] >> bit) & 1;
			W[x] = (f_x == 0) ? 1 : -1;
		}

		FWAT(W);

		int ci_bit = 0;

		for (int m = 1; m <= GFConfig::n; ++m) {

			bool is_imun = true;

			for (uint32_t x = 1; x < GFConfig::ord_GF; ++x) {

				if (std::popcount(x) == m) {
					if (W[x] != 0) {
						is_imun = false;
						break; 
					}
				}
			}


			if (is_imun) {
				ci_bit = m;
			}
			else {
				break;
			}
		}

		if (ci_bit < min_ci) {
			min_ci = ci_bit;
		}

		std::println("		{:2}  | {:15}", bit, ci_bit);
	}

	std::println("		----------------------------------");

	return min_ci;
}

void coef_prop() {

	std::println("\n	  Коефіцієнти розповсюдження помилок та Відхилення");
	std::println("		{}", std::string(231, '-'));
	std::println("		Біт \\ Вектор помилки (e)");

	std::print("		     |");

	for (int i = 0; i < GFConfig::n; ++i) {
		std::print(" {:>12} |", std::format("e_{}", i));
	}

	std::println("\n		{}", std::string(231, '-'));

	int ideal = 1 << (GFConfig::n - 1);

	bool sac = true;

	for (int bit = 0; bit < GFConfig::n; ++bit) {

		std::print("		  {:2} |", bit);

		for (int i = 0; i < GFConfig::n; ++i) {

			uint32_t e = (1U << i); 
			int K_i = 0;

			for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {

				int f_x = (table_F[x] >> bit) & 1;
				int f_xe = (table_F[x ^ e] >> bit) & 1;


				if (f_x != f_xe) {
					K_i++;
				}
			
			}

			if (K_i != ideal) {
				sac = false;
			}

			double dev = (std::abs(K_i - ideal) / (double)ideal) * 100.0;

			std::print(" {:5}({:1.2f}%) |", K_i, dev);
		}
		std::println();
	}
	std::println("		{}", std::string(231, '-'));

	std::println("		Наявність строгого лавинного критерію нульового рівня: {}", sac ? "ТАК" : "НІ");
}

void coef_prop_fun() {

	std::println("		------------------------------------------------------------------");
	std::println("		 Вектор e_i | Зміни (K_i) |   Ідеал  | Відхилення (eps) | СЛЕ ");
	std::println("		------------------------------------------------------------------");
	int ideal = (1 << (GFConfig::n - 1) ) * GFConfig::n;

	bool lav_ever = true;

	for (int i = 0; i < GFConfig::n; ++i) {

		int K_i = 0;
		uint32_t e = (1U << i);
		
		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {

			uint32_t f_x = static_cast<uint32_t>(table_F[x]);
			uint32_t f_xe = static_cast<uint32_t>(table_F[x ^ e]);

			uint32_t f_xor = f_x ^ f_xe;

			K_i += std::popcount(f_xor);

			}

			double dev = (std::abs(K_i - ideal) / (double)ideal) * 100.0;

			bool lav_eff = (dev == 0.0);

			if (!lav_eff) lav_ever = false;

			std::println("		 e_{:<8} | {:<11} | {:<8} | {:>14.2f}% | {}", i, K_i, ideal, dev, lav_eff ? "Так" : "Ні");
	}
	std::println("		------------------------------------------------------------------");

	std::println("		Наявність СЛЕ в середньому: {}", lav_ever ? "ТАК" : "НІ");
}

void max_diff_prob() {

	int max_diff = 0;

	for (uint32_t a = 1; a < GFConfig::ord_GF; ++a) {

		std::vector<int> count(GFConfig::ord_GF, 0);

		for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) {

			uint32_t val_x = static_cast<uint32_t>(table_F[x]);
			uint32_t val_xa = static_cast<uint32_t>(table_F[x ^ a]);

			uint32_t b = val_x ^ val_xa;
			count[b]++;
		}

		for (uint32_t b = 0; b < GFConfig::ord_GF; ++b) {
			if (count[b] > max_diff) {
				max_diff = count[b];
			}
		}
	}

	double mdp = (double)max_diff / GFConfig::ord_GF;

	std::println("		MDP: {} / {} = {:.6f}", max_diff, GFConfig::ord_GF, mdp);
}


void solve_a(int pow) {
	
	for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) table_F[x] = gf_pow(x, pow);
	std::println("a) f(x) = x^{}:", pow);
	std::println("    - Disbalance:");
	int balanced = disbalanced_bit();
	std::println("\n		Багатовимірної булевої функція disbal(f(x)) = x^{} = {}: {}", pow, balanced, balanced == 0 ? "ЗБАЛАНСОВАНА" : "НЕЗБАЛАНСОВАНА");

	std::println("\n    - deg:");
	int max_degree = deg();
	std::println("\n		Максимальний алгебраїчний степінь багатовимірної булевої функції f(x) = x^{}: {}", pow, max_degree);

	std::println("\n    - NL:");
	int NL = nonlinearity();
	std::println("\n		Нелінійність багатовимірної булевої функції f(x) = x^{}: {}", pow, NL);

	std::println("\n    - Correlation Immunity:");
	int CI = correlation_immunity();
	std::println("\n		Кореляційна імунітет багатовимірної булевої функції f(x) = x^{}: {}", pow, CI);

	std::println("\n    - Coef Propagation:");
	coef_prop();
	std::println();

}


void solve_b(int pow) {

	for (uint32_t x = 0; x < GFConfig::ord_GF; ++x) table_F[x] = gf_pow(x, pow);

	std::println("b) f(x) = x^{}:", pow);
	std::println("    - deg f(x) = x^{}:", pow);
	int max_degree = deg();
	std::println("\n		Максимальний алгебраїчний степінь багатовимірної булевої функції f(x) = x^{}: {}", pow, max_degree);

	std::println("\n    - Coef Propagation f(x) = x^{}:", pow);
	coef_prop_fun();

	std::println("\n    - Max Diff Prob f(x) = x^{}:", pow);
	max_diff_prob();
	std::println();

}


int main() {

	std::println("• • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • ");
	std::println("ФІ-33 Кульчицький Орест, {} варіант", GFConfig::v);
	std::println("Configuration: GF_(2^{}), p(x) =  {},", GFConfig::n, poly_print(GFConfig::GF_poly));
	std::println("\tord_GF: {}, N: {}, M: {}", GFConfig::ord_GF, GFConfig::N, GFConfig::M);
	std::println("• • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • • \n");

	solve_a(GFConfig::N);
	solve_b(GFConfig::N);
	solve_a(GFConfig::M);
	solve_b(GFConfig::M);


	return 0;
}
