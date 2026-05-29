#pragma once

#include <concepts>
#include <cmath>

namespace lingebra {

	template<typename T>
	concept Number = requires(T a, T b) {
		{ a + b } -> std::convertible_to<T>;
		{ a - b } -> std::convertible_to<T>;
		{ a * b } -> std::convertible_to<T>;
		{ a / b } -> std::convertible_to<T>;
		{ a += b } -> std::convertible_to<T>;
		{ a -= b } -> std::convertible_to<T>;
		{ a *= b } -> std::convertible_to<T>;
		{ a /= b } -> std::convertible_to<T>;
		{ a == b } -> std::convertible_to<bool>;
		{ a != b } -> std::convertible_to<bool>;
		{ a < b } -> std::convertible_to<bool>;
		{ a <= b } -> std::convertible_to<bool>;
		{ a > b } -> std::convertible_to<bool>;
		{ a >= b } -> std::convertible_to<bool>;
		{ -a } -> std::convertible_to<T>;
		{ T(0) };
		{ T(1) };
	};

	template<typename M>
	concept ReadonlyMatrix = requires(const M & cm, M m, size_t row, size_t col) {
		typename M::value_type;

		requires Number<typename M::value_type>;

		{ cm.rows() } -> std::convertible_to<size_t>;
		{ cm.cols() } -> std::convertible_to<size_t>;
		{ cm(row, col) } -> std::convertible_to<const typename M::value_type&>;
	};

	template<typename M>
	concept MutableMatrix = requires(M m, size_t row, size_t col) {
		requires ReadonlyMatrix<M>;
		{ m(row, col) } -> std::convertible_to<typename M::value_type&>;
	};

	template<typename M>
	concept MatrixConstructible = requires(size_t rows, size_t cols) {
		{ M(rows, cols) };
	};

	template<typename V>
	concept ReadonlyVector = requires(const V & cv, V v, size_t index) {
		typename V::value_type;

		requires Number<typename V::value_type>;

		{ cv.size() } -> std::convertible_to<size_t>;
		{ cv(index) } -> std::convertible_to<const typename V::value_type&>;
	};

	template<typename V>
	concept MutableVector = requires(V v, size_t index) {
		requires ReadonlyVector<V>;
		{ v(index) } -> std::convertible_to<typename V::value_type&>;
	};

	template<typename V>
	concept VectorConstructible = requires(size_t size) {
		{ V(size) };
	};

	template<typename F, typename T>
	concept ScalarFunc = requires(F f, const T & arg1, const T & arg2) {
		requires Number<T>;

		{ f(arg1, arg2) } -> std::convertible_to<T>;
	};

#pragma region Traits

	template<Number T>
	struct number_traits {
	public:
		static T log(const T& x) = delete;
		static T exp(const T& x) = delete;

		static T pow(T base, long long exp) {
			if (exp == 0) return T(1);

			bool negative = exp < 0;
			if (negative)
				exp = -exp;

			T result = T(1);
			while (exp > 9) {
				if (exp % 2 == 1) {
					result *= base;
				}

				base *= base;
				exp /= 2;
			}

			return negative ? T(1) / result : result;
		}

		static T pow(T base, double x) {
			return exp(x * log(base));
		}

		static const T& max(const T& a, const T& b) {
			return b < a ? a : b;
		}

		static const T& min(const T& a, const T& b) {
			return a < b ? a : b;
		}

		static T abs(const T& x) {
			return x < T(0) ? -x : x;
		}

		static T sign(const T& x) {
			return x < T(0) ? -T(1) : T(1);
		}

		static void swap(T& a, T& b) = delete;
		static T sqrt(T x) = delete;
	};

	template<>
	struct number_traits<double> {
		static double log(double x) { return std::log(x); }
		static double exp(double x) { return std::exp(x); }

		static double pow(double base, double x) { return std::pow(base, x); }
		static double min(const double& a, const double& b) { return std::min(a, b); }
		static double max(const double& a, const double& b) { return std::max(a, b); }
		static double abs(const double& x) { return std::abs(x); }
		static void swap(double& a, double& b) { return std::swap(a, b); }
		static double sqrt(double x) { return std::sqrt(x); }
	};

#pragma endregion
}