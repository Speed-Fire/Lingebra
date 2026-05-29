#pragma once

#include "LingebraConcepts.h"
#include "MatrixBase.h"
#include "DenseMatrix.h"
#include "copying.h"

namespace lingebra {

	template<MutableMatrix Matrix>
	class TransposedMatrix : public MatrixBase<TransposedMatrix<Matrix>> {
	public:
		using value_type = typename Matrix::value_type;

	private:
		Matrix& m_matrix;

	public:
		TransposedMatrix(Matrix& matrix) : m_matrix(matrix) {}

		size_t rows() const { return m_matrix.cols(); }
		size_t cols() const { return m_matrix.rows(); }

		value_type& operator()(size_t row, size_t col) {
			return m_matrix(col, row);
		}

		const value_type& operator()(size_t row, size_t col) const {
			return m_matrix(col, row);
		}
	};

	template<ReadonlyMatrix Matrix>
	class ReadonlyTransposedMatrix : public MatrixBase<ReadonlyTransposedMatrix<Matrix>> {
	public:
		using value_type = typename Matrix::value_type;

	private:
		const Matrix& m_matrix;

	public:
		ReadonlyTransposedMatrix(const Matrix& matrix) : m_matrix(matrix) {}

		size_t rows() const { return m_matrix.cols(); }
		size_t cols() const { return m_matrix.rows(); }

		const value_type& operator()(size_t row, size_t col) const {
			return m_matrix(col, row);
		}
	};

	template<MutableMatrix Matrix>
	TransposedMatrix<Matrix> transpose(Matrix& matrix) {
		return TransposedMatrix(matrix);
	}

	template<ReadonlyMatrix Matrix>
	ReadonlyTransposedMatrix<Matrix> transpose(Matrix& matrix) {
		return ReadonlyTransposedMatrix(matrix);
	}

	template<ReadonlyMatrix Matrix>
	DenseMatrix<typename Matrix::value_type> transpose(const Matrix& matrix) {
		auto tr = ReadonlyTransposedMatrix(matrix);

		return copy(tr);
	}
}