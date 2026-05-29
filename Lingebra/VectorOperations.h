#pragma once

#include "LingebraConcepts.h"
#include "Vector.h"

#include <stdexcept>
#include <type_traits>
#include <cmath>

namespace lingebra {

	template<MutableVector Vec1, ReadonlyVector Vec2, typename F>
		requires ScalarFunc<F, std::common_type_t<typename Vec1::value_type, typename Vec2::value_type>>
	static void transform_vector_inplace(Vec1& vector1, const Vec2& vector2, F func) {
		if (vector1.size() != vector2.size()) {
			throw std::runtime_error("Vectors must have the same size.");
		}

		using T = typename Vec1::value_type;

		for (size_t i = 0; i < result.size(); i++) {
			vector1(i) = func(T(vector1(i)), T(vector2(i)));
		}
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2, typename F>
		requires ScalarFunc<F, std::common_type_t<typename Vec1::value_type, typename Vec2::value_type>>
	static auto transform_vector(const Vec1& vector1, const Vec2& vector2, F func) {
		using common = std::common_type_t<typename Vec1::value_type, typename Vec2::value_type>;
		Vector<common> result = copy<Vec1, common>(vector1);
		transform_vector_inplace(result, vector2, func);
		return result;
	}

	template<MutableVector Vec, Number T2, typename F>
		requires ScalarFunc<F, std::common_type_t<typename Vec::value_type, T2>>
	static void scalar_transform_vector_inplace(Vec& vector, const T2& scalar, F func) {
		using T = typename Vec::value_type;

		for (size_t i = 0; i < result.size(); i++) {
			vector(i) = func((T)vector(i), (T)scalar);
		}
	}

	template<ReadonlyVector Vec, Number T2, typename F>
		requires ScalarFunc<F, std::common_type_t<typename Vec::value_type, T2>>
	static auto scalar_transform_vector(const Vec& vector, const T2& scalar, F func) {
		using common = std::common_type_t<typename Vec::value_type, T2>;
		Vector<common> result = copy<Vec, common>(vector);
		scalar_transform_vector_inplace(result, scalar, func);
		return result;
	}

	template<MutableVector Vec1, ReadonlyVector Vec2>
	auto add_vectors_inplace(Vec1& vector1, const Vec2& vector2) {
		return transform_vector_inplace(vector1, vector2, [](const auto& arg1, const auto& arg2) { return arg1 + arg2; });
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2>
	auto add_vectors(const Vec1& vector1, const Vec2& vector2) {
		return transform_vector(vector1, vector2, [](const auto& arg1, const auto& arg2) { return arg1 + arg2; });
	}

	template<MutableVector Vec1, ReadonlyVector Vec2>
	auto subtract_vectors_inplace(Vec1& vector1, const Vec2& vector2) {
		return transform_vector_inplace(vector1, vector2, [](const auto& arg1, const auto& arg2) { return arg1 - arg2; });
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2>
	auto subtract_vectors(const Vec1& vector1, const Vec2& vector2) {
		return transform_vector(vector1, vector2, [](const auto& arg1, const auto& arg2) { return arg1 - arg2; });
	}

	template<MutableVector Vec1, ReadonlyVector Vec2>
	auto multiply_vectors_inplace(Vec1& vector1, const Vec2& vector2) {
		return transform_vector_inplace(vector1, vector2, [](const auto& arg1, const auto& arg2) { return arg1 * arg2; });
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2>
	auto multiply_vectors(const Vec1& vector1, const Vec2& vector2) {
		return transform_vector(vector1, vector2, [](const auto& arg1, const auto& arg2) { return arg1 * arg2; });
	}

	template<MutableVector Vec, Number T1>
	auto multiply_vector_scalar_inplace(Vec& vector, const T1& scalar) {
		return scalar_transform_vector_inplace(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 * arg2; });
	}

	template<ReadonlyVector Vec, Number T1>
	auto multiply_vector_scalar(const Vec& vector, const T1& scalar) {
		return scalar_transform_vector(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 * arg2; });
	}

	template<MutableVector Vec, Number T1>
	auto divide_vector_scalar_inplace(Vec& vector, const T1& scalar) {
		if (scalar == T1(0)) {
			throw std::runtime_error("Cannot divide by zero.");
		}

		return scalar_transform_vector_inplace(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 / arg2; });
	}

	template<ReadonlyVector Vec, Number T1>
	auto divide_vector_scalar(const Vec& vector, const T1& scalar) {
		if (scalar == T1(0)) {
			throw std::runtime_error("Cannot divide by zero.");
		}

		return scalar_transform_vector(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 / arg2; });
	}

	template<MutableVector Vec, Number T1>
	auto add_vector_scalar_inplace(Vec& vector, const T1& scalar) {
		return scalar_transform_vector_inplace(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 + arg2; });
	}

	template<ReadonlyVector Vec, Number T1>
	auto add_vector_scalar(const Vec& vector, const T1& scalar) {
		return scalar_transform_vector(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 + arg2; });
	}

	template<MutableVector Vec, Number T1>
	auto subtract_vector_scalar_inplace(Vec& vector, const T1& scalar) {
		return scalar_transform_vector_inplace(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 - arg2; });
	}

	template<ReadonlyVector Vec, Number T1>
	auto subtract_vector_scalar(const Vec& vector, const T1& scalar) {
		return scalar_transform_vector(vector, scalar, [](const auto& arg1, const auto& arg2) { return arg1 - arg2; });
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2>
	auto dot_product(const Vec1& vector1, const Vec2& vector2) {
		if (vector1.size() != vector2.size()) {
			throw std::runtime_error("Vectors must have the same size.");
		}

		using common = std::common_type_t<typename Vec1::value_type, typename Vec2::value_type>;
		common result = common(0);

		for (size_t i = 0; i < vector1.size(); i++) {
			result += common(vector1(i)) * common(vector2(i));
		}
		
		return result;
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2>
	auto cross_product_3(const Vec1& vector1, const Vec2& vector2) {
		if (vector1.size() != 3) {
			throw std::runtime_error("Vector size must equal to 3.");
		}

		if (vector1.size() != vector2.size()) {
			throw std::runtime_error("Vectors must have the same size.");
		}

		using common = std::common_type_t<typename Vec1::value_type, typename Vec2::value_type>;

		Vector<common> result = Vector<common>(3);
		result(0) = common(vector1(0)) * common(vector2(1)) - common(vector1(1)) * common(vector2(0));
		result(1) = common(vector1(1)) * common(vector2(2)) - common(vector1(2)) * common(vector2(1));
		result(2) = common(vector1(2)) * common(vector2(0)) - common(vector1(0)) * common(vector2(2));

		return result;
	}

	template<ReadonlyVector Vec, ReadonlyVector... Vecs>
	static bool allSameSize(size_t expected, const Vec& first, const Vecs&... rest) {
		if (first.size() != expected) return false;
		if constexpr (sizeof...(rest) == 0) return true;
		else return allSameSize(expected, rest...);
	}

	template<ReadonlyVector Vec, ReadonlyVector... Vecs>
	Vec crossProductN(const Vec& first, const Vecs&... rest) {
		constexpr size_t vecCount = sizeof...(rest) + 1;
		size_t vecSize = first.size();

		if ((vecCount + 1) != vecSize) {
			throw std::runtime_error("Vector size must equal number of vector plus one.");
		}
		if (!AllSameSize(vecSize, first, rest)) {
			throw std::runtime_error("All vectors must have the same size.");
		}
	}

	template<ReadonlyVector Vec>
	Vec::value_type normL1(const Vec& vector) {
		using T = typename Vec::value_type;
		T result = T(0);

		for (size_t i = 0; i < vector.size(); i++) {
			result += number_traits<T>::abs(vector(i));
		}
		return result;
	}

	template<ReadonlyVector Vec>
	Vec::value_type normL2(const Vec& vector) {
		using T = typename Vec::value_type;
		T result = T(0);

		for (size_t i = 0; i < vector.size(); i++) {
			result += vector(i) * vector(i);
		}
		return number_traits<T>::sqrt(result);
	}

	template<ReadonlyVector Vec>
	Vec::value_type normMax(const Vec& vector) {
		using T = typename Vec::value_type;
		T result = T(0);

		for (size_t i = 0; i < vector.size(); i++) {
			result = number_traits<T>::max(result, number_traits<T>::abs(vector(i)));
		}
		return result;
	}
}