#pragma once

#include "LingebraConcepts.h"
#include "MatrixBase.h"

#include <vector>
#include <stdexcept>

namespace lingebra {

	template<MutableMatrix Mat>
	class SubMatrix : public MatrixBase<SubMatrix<Mat>> {
	public:
		using value_type = typename Mat::value_type;

	private:
		Mat& m_matrix;
		std::vector<size_t> m_rows;
		std::vector<size_t> m_cols;

	public:
		SubMatrix(Mat& matrix, std::initializer_list<size_t> rows,
			std::initializer_list<size_t> cols)
			:
			m_matrix(matrix),
			m_rows(rows),
			m_cols(cols)
		{
		}

		SubMatrix(Mat& matrix, const std::vector<size_t>& rows,
			const std::vector<size_t>& cols)
			:
			m_matrix(matrix),
			m_rows(rows),
			m_cols(cols)
		{
		}

		SubMatrix(Mat& matrix, std::vector<size_t>&& rows,
			std::vector<size_t>&& cols)
			:
			m_matrix(matrix),
			m_rows(std::move(rows)),
			m_cols(std::move(cols))
		{
		}

		size_t rows() const { return m_rows.size(); }
		size_t cols() const { return m_cols.size(); }

		value_type& operator()(size_t row, size_t col) {
			return m_matrix(m_rows[row], m_cols[col]);
		}

		const value_type& operator()(size_t row, size_t col) const {
			return m_matrix(m_rows[row], m_cols[col]);
		}
	};

	template<MutableMatrix Mat>
	auto get_submatrix(Mat& matrix, std::initializer_list<size_t> rows, std::initializer_list<size_t> cols) {
		return SubMatrix(matrix, rows, cols);
	}

	template<MutableMatrix Mat>
	auto get_submatrix(Mat& matrix, size_t row_from, size_t col_from, size_t row_count, size_t col_count) {
		if (row_from + row_count >= matrix.rows()) {
			throw std::runtime_error("Rows are out of range.");
		}
		if (col_from + col_count >= matrix.cols()) {
			throw std::runtime_error("Columnss are out of range.");
		}
		
		std::vector<size_t> rowsl = std::vector<size_t>(matrix.rows() - 1);
		std::vector<size_t> colsl = std::vector<size_t>(matrix.cols() - 1);

		for (size_t i = 0; i < row_count; i++) rowsl[i] = row_from + i;
		for (size_t i = 0; i < col_count; i++) colsl[i] = col_from + i;

		return SubMatrix<Mat>(matrix, std::move(rows), std::move(cols));
	}

	template<MutableMatrix Mat>
	auto get_submatrix(Mat& matrix, size_t row_from, size_t col_from){
		return get_submatrix(matrix, row_from, col_from, matrix.rows() - row_from, matrix.cols() - col_from);
	}

	template<MutableMatrix Mat>
	auto get_minor_submatrix(Mat& matrix, size_t row, size_t col) {
		if (matrix.cols() != matrix.rows()) {
			throw std::runtime_error("The matrix must be square.");
		}

		std::vector<size_t> rows = std::vector<size_t>(matrix.rows() - 1);
		std::vector<size_t> cols = std::vector<size_t>(matrix.cols() - 1);

		for (size_t i = 0, id = 0; i < matrix.rows(); i++) {
			if (i == row) continue;
			rows[id++] = i;
		}
		for (size_t j = 0, id = 0; j < matrix.cols(); j++) {
			if (j == row) continue;
			cols[id++] = j;
		}

		return SubMatrix<Mat>(matrix, std::move(rows), std::move(cols));
	}
}