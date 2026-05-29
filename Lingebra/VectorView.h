#pragma once

#include "LingebraConcepts.h"

#include <stdexcept>

namespace lingebra {

	template<MutableMatrix Mat>
	class VectorView {
	public:
		using value_type = typename Mat::value_type;

	private:
		Mat& m_matrix;
		size_t m_pos_index, m_start_index, m_size;
		bool m_isColumn;

	public:
		VectorView(Mat& matrix, size_t index, size_t startIndex, bool isColumn) : m_matrix(matrix) {
			if (isColumn && index >= matrix.cols()) {
				throw std::runtime_error("Column index is out of range.");
			}
			if (!isColumn && index >= matrix.rows()) {
				throw std::runtime_error("Row index is out of range.");
			}

			m_pos_index = index;
			m_isColumn = isColumn;
			m_start_index = startIndex;
			m_size = (m_isColumn ? m_matrix.rows() : m_matrix.cols()) - m_start_index;
		}

		VectorView(Mat& matrix, size_t index, bool isColumn)
			: VectorView(matrix, index, 0, isColumn) { }

		size_t size() const { return m_size; }

		value_type& operator()(size_t index) {
			return m_isColumn ? m_matrix(m_start_index + index, m_pos_index) : m_matrix(m_pos_index, m_start_index + index);
		}

		const value_type& operator()(size_t index) const {
			return m_isColumn ? m_matrix(m_start_index + index, m_pos_index) : m_matrix(m_pos_index, m_start_index + index);
		}
	};

	template<ReadonlyMatrix Mat>
	class ReadonlyVectorView {
	public:
		using value_type = typename Mat::value_type;

	private:
		const Mat& m_matrix;
		size_t m_pos_index, m_start_index, m_size;
		bool m_isColumn;

	public:
		ReadonlyVectorView(const Mat& matrix, size_t index, size_t startIndex, bool isColumn) : m_matrix(matrix) {
			if (isColumn && index >= matrix.cols()) {
				throw std::runtime_error("Column index is out of range.");
			}
			if (!isColumn && index >= matrix.rows()) {
				throw std::runtime_error("Row index is out of range.");
			}

			m_pos_index = index;
			m_isColumn = isColumn;
			m_start_index = startIndex;
			m_size = (m_isColumn ? m_matrix.rows() : m_matrix.cols()) - m_start_index;
		}

		ReadonlyVectorView(const Mat& matrix, size_t index, bool isColumn)
			: ReadonlyVectorView(matrix, index, 0, isColumn) {
		}

		size_t size() const { return m_size; }

		const value_type& operator()(size_t index) const {
			return m_isColumn ? m_matrix(m_start_index + index, m_pos_index) : m_matrix(m_pos_index, m_start_index + index);
		}
	};

	template<MutableMatrix Mat>
	auto get_matrix_row(Mat& matrix, size_t row, size_t startIndex = 0) {
		return VectorView<Mat>(matrix, row, startIndex, false);
	}

	template<MutableMatrix Mat>
	auto get_matrix_col(Mat& matrix, size_t col, size_t startIndex = 0) {
		return VectorView<Mat>(matrix, col, startIndex, true);
	}

	template<ReadonlyMatrix Mat>
	auto get_matrix_row(const Mat& matrix, size_t row, size_t startIndex = 0) {
		return ReadonlyVectorView<Mat>(matrix, row, startIndex, false);
	}

	template<ReadonlyMatrix Mat>
	auto get_matrix_col(const Mat& matrix, size_t col, size_t startIndex = 0) {
		return ReadonlyVectorView<Mat>(matrix, col, startIndex, true);
	}
}