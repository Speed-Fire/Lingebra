#pragma once

#include "LingebraConcepts.h"
#include "Vector.h"

#include <stdexcept>
#include <type_traits>

namespace lingebra {


	static const size_t c_mmv_multiply_bj_tile = 64;
	static const size_t c_mmv_multiply_bk_tile = 32;

	template<ReadonlyMatrix Mat, ReadonlyVector Vec>
	auto multiply_matrix_vector(const Mat& matrix, const Vec& vector) {
		if (matrix.cols() != vector.size()) {
			throw std::runtime_error("Matrix column count must equal vector size.");
		}
		
		auto matview = as_column_matrix(vector);
		return multiply_matrices(matrix, matview);
	}

	template<ReadonlyMatrix Mat, ReadonlyVector Vec>
	auto multiply_vector_matrix(const Vec& vector, const Mat& matrix) {
		if (vector.size() != matrix.rows()) {
			throw std::runtime_error("Vector size must equal matrix row count.");
		}

		using common = std::common_type_t<typename Mat::value_type, typename Vec::value_type>;
		size_t size = matrix.cols();
		Vector<common> result = make_vector<common>(size, common(0));

		for (size_t kk = 0; kk < matrix.rows(); kk += c_mmv_multiply_bk_tile) {
			for (size_t jj = 0; jj < size; jj += c_mmv_multiply_bj_tile) {
				for (size_t k = kk; k < std::min(k + c_mmv_multiply_bk_tile, matrix.rows()); k++) {
					for (size_t j = jj; j < std::min(j + c_mmv_multiply_bj_tile, size); j++) {
						result(j) += vector(j) * matrix(k, j);
					}
				}
			}
		}
		return result;
	}

	template<ReadonlyVector Vec1, ReadonlyVector Vec2>
	auto multiply_vector_vectorT(const Vec1& vector1, const Vec2& vector2) {
		if (vector1.size() != vector2.size()) {
			throw std::runtime_error("Vectors must have the same size.");
		}

		auto vertMat = as_column_matrix(vector1);
		auto horMat = as_row_matrix(vector2);
		return multiply_matrices(vertMat, horMat);
	}
}