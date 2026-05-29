#pragma once

#include "LingebraConcepts.h"
#include "MatrixBase.h"

namespace lingebra {

	template<MutableVector Vec>
	class MatrixView : public MatrixBase<MatrixView<Vec>> {
	public:
		using value_type = typename Vec::value_type;

	private:
		Vec& m_vector;
		bool m_isColumn;

	public:
		MatrixView(Vec& vector, bool isColumn) : m_vector(vector), m_isColumn(isColumn) {}

		size_t rows() const { return m_isColumn ? m_vector.size() : 1; }
		size_t cols() const { return m_isColumn ? 1 : m_vector.size(); }

		value_type& operator()(size_t row, size_t col) {
			return m_vector(m_isColumn ? row : col);
		}

		const value_type& operator()(size_t row, size_t col) const {
			return m_vector(m_isColumn ? row : col);
		}
	};

	template<ReadonlyVector Vec>
	class ReadonlyMatrixView : public MatrixBase<ReadonlyMatrixView<Vec>> {
	public:
		using value_type = typename Vec::value_type;

	private:
		const Vec& m_vector;
		bool m_isColumn;

	public:
		ReadonlyMatrixView(const Vec& vector, bool isColumn) : m_vector(vector), m_isColumn(isColumn) {}

		size_t rows() const { return m_isColumn ? m_vector.size() : 1; }
		size_t cols() const { return m_isColumn ? 1 : m_vector.size(); }

		const value_type& operator()(size_t row, size_t col) const {
			return m_vector(m_isColumn ? row : col);
		}
	};

	template<MutableVector Vec>
	auto as_row_matrix(Vec& vector) {
		return MatrixView<Vec>(vector, false);
	}

	template<MutableVector Vec>
	auto as_column_matrix(Vec& vector) {
		return MatrixView<Vec>(vector, true);
	}

	template<ReadonlyVector Vec>
	auto as_row_matrix(const Vec& vector) {
		return ReadonlyMatrixView<Vec>(vector, false);
	}

	template<ReadonlyVector Vec>
	auto as_column_matrix(const Vec& vector) {
		return ReadonlyMatrixView<Vec>(vector, true);
	}
}