#pragma once

#include "LingebraConcepts.h"
#include "DenseMatrix.h"
#include "SubMatrix.h"
#include "copying.h"
#include "VectorView.h"
#include "VectorOperations.h"
#include "MatrixOperations.h"
#include "MatrixVectorOperations.h"

namespace lingebra {

	template<Number T>
	class QRDecomposition
	{
	public:
		using value_type = T;

	private:
		DenseMatrix<T> m_qr;
		std::vector<T> m_taus;

	public:
		QRDecomposition(DenseMatrix<T>&& matrix, std::vector<T>&& taus) 
			: m_qr(std::move(matrix)), m_taus(std::move(taus)) {}
		QRDecomposition() = delete;
	};

	template<ReadonlyMatrix Mat>
	QRDecomposition<typename Mat::value_type> qr_decompose(const Mat& matrix) {
		auto mat = copy(matrix);
		return qr_decompose_inplace(std::move(matrix));
	}

	template<Number T>
	QRDecomposition<T> qr_decompose_inplace(DenseMatrix<T>&& matrix) {
		size_t rows = matrix.rows();
		size_t cols = matrix.cols();

		size_t size = std::min(rows, cols);
		std::vector<T> taus = std::vector<T>(size);
		for (size_t i = 0; i < size; i++) {
			auto vec = get_matrix_col(matrix, i, i);

			T norm = normL2(vec);
			if (norm == 0) {
				taus[i] = 0;
				continue;
			}

			T alpha = -number_traits<T>::sign(vec(i)) * norm;
			T v0 = vec(i) - alpha;
			divide_vector_scalar_inplace(vec, v0);
			vec(i) = alpha;
			taus[i] = v0 / alpha;

			for (size_t j = i + 1; j < cols; j++) {
				auto vec2 = get_matrix_col(matrix, j, i);
				T dot = dot_product(vec, vec2) - vec(0) * vec2(0) + vec2(0);
				dot *= taus[i];
				vec2(0) -= dot;

				for (size_t k = 1;k < rows - i; k++) {
					vec2(k) -= dot * vec(k);
				}
			}
		}

		return QRDecomposition<T>(std::move(matrix), std::move(taus));
	}
}