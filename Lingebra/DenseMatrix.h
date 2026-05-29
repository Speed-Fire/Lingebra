#pragma once

#include "LingebraConcepts.h"
#include "MatrixBase.h"
#include <vector>
#include <stdexcept>

namespace lingebra {

	template<Number T>
	class DenseMatrix;

	template<Number T>
	DenseMatrix<T> make_matrix(size_t rows, size_t cols);

	template<Number T>
	DenseMatrix<T> make_matrix(size_t rows, size_t cols, T filling);

	template<Number T>
	DenseMatrix<T> make_matrix(const std::initializer_list<std::initializer_list<T>>& init);

	template<Number T>
	DenseMatrix<T> make_square_matrix(size_t size);

	template<Number T>
	DenseMatrix<T> make_square_matrix(size_t size, T filling);

	template<Number T>
	DenseMatrix<T> make_identity_matrix(size_t size);

	template<Number T>
	class DenseMatrix : public MatrixBase<DenseMatrix<T>> {
	public:
		using value_type = T;

	private:
		std::vector<T> m_data;
		size_t m_rows, m_cols;

	public:
		DenseMatrix(size_t rows, size_t cols) : m_rows(rows), m_cols(cols) {
			m_data = std::vector<T>(m_rows * m_cols);
		}

		DenseMatrix(DenseMatrix<T>&& matrix) : 
			m_data(std::move(matrix.m_data)),
			m_rows(std::move(matrix.m_rows)),
			m_cols(std::move(matrix.m_cols)) { }

		size_t rows() const { return m_rows; }
		size_t cols() const { return m_cols; }

		T& operator()(size_t row, size_t col) {
			return m_data[row * m_cols + col];
		}

		const T& operator()(size_t row, size_t col) const {
			return m_data[row * m_cols + col];
		}
	};

	template<Number T>
	DenseMatrix<T> make_matrix(size_t rows, size_t cols) {
		return DenseMatrix<T>(rows, cols);
	}

	template<Number T>
	DenseMatrix<T> make_matrix(size_t rows, size_t cols, T filling) {
		auto matrix = DenseMatrix<T>(rows, cols);
		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				matrix(i, j) = filling;
			}
		}

		return matrix;
	}

	template<Number T>
	DenseMatrix<T> make_matrix(const std::initializer_list<std::initializer_list<T>>& init) {
		size_t rows = init.size();
		size_t cols = init.begin()->size();


		for (auto& row : init) {
			if (row.size() != cols) {
				throw std::runtime_error("Invalid matrix");
			}
		}
		auto matrix = make_matrix<T>(rows, cols);

		size_t i = 0, j = 0;
		for (auto& row : init) {
			for (auto& elem : row) {
				matrix(i, j++) = elem;
			}
			i++;
			j = 0;
		}

		return matrix;
	}

	template<Number T>
	DenseMatrix<T> make_square_matrix(size_t size) {
		return make_matrix<T>(size, size);
	}

	template<Number T>
	DenseMatrix<T> make_square_matrix(size_t size, T filling) {
		return make_matrix<T>(size, size, filling);
	}

	template<Number T>
	DenseMatrix<T> make_identity_matrix(size_t size) {
		auto matrix = make_square_matrix<T>(size);
		for (size_t i = 0; i < size; i++)
			matrix(i, i) = T(1);

		return matrix;
	}

	DenseMatrix<int> make_permutation_matrix(const std::vector<size_t>& pivots) {
		size_t size = pivots.size();
		auto matrix = make_square_matrix<int>(size);
		for (size_t i = 0; i < size; i++) {
			for (size_t j = 0; j < size; j++) {
				if (pivots[i] == j) {
					matrix(i, j) = 1;
					j++;
					break;
				}
			}
		}
		return matrix;
	}
}