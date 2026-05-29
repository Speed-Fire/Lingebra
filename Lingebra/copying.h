#pragma once

#include "LingebraConcepts.h"
#include "DenseMatrix.h"
#include "Vector.h"

#include <stdexcept>

namespace lingebra {

	template<ReadonlyMatrix Mat, Number T = typename Mat::value_type>
	auto copy(const Mat& matrix) {
		auto result = DenseMatrix<T>(matrix.rows(), matrix.cols());
		for (size_t i = 0; i < matrix.rows(); i++) {
			for (size_t j = 0; j < matrix.cols(); j++) {
				result(i, j) = (T)matrix(i, j);
			}
		}
		return result;
	}

	template<ReadonlyVector Vec, Number T = typename Vec::value_type>
	auto copy(const Vec& vector) {
		auto result = Vector<T>(vector.size());
		for (size_t i = 0; i < vector.size(); i++) {
			result(i) = (T)vector(i);
		}
		return result;
	}

	template<ReadonlyVector Vec, MutableVector MVec>
	void copy_inplace(const Vec& source, MVec& dest) {
		if (source.size() != dest.size()) {
			throw std::runtime_error("Source and Dest must have the same size.");
		}
		size_t size = source.size();
		using TDest = typename MVec::value_type;
		for (size_t i = 0; i < size; i++) {
			dest(i) = (TDest)source(i);
		}
	}
}