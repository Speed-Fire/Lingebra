#pragma once

#include "LingebraConcepts.h"
#include "DenseMatrix.h"

namespace lingebra {

	namespace capi {


		template<Number T>
		class IMatrix {
		public:
			using value_type = T;
			using copy_type = IMatrix<T>*;

			virtual size_t rows() const = 0;
			virtual size_t cols() const = 0;

			virtual const T& operator()(size_t row, size_t col) const = 0;
			virtual T& operator()(size_t row, size_t col) = 0;
			virtual copy_type copy() const = 0;
		};

		template<Number T>
		class DenseMatrixWrapper : public IMatrix<T> {
		private:
			DenseMatrix<T> m_matrix;

		public:
			DenseMatrixWrapper(size_t rows, size_t cols) : m_matrix(rows, cols) {}
			DenseMatrixWrapper(DenseMatrix<T>&& matrix) : m_matrix(std::move(matrix)) {}

			size_t rows() const override { return m_matrix.rows(); }
			size_t cols() const override { return m_matrix.cols(); }

			const T& operator()(size_t row, size_t col) const override { return m_matrix(row, col); }
			T& operator()(size_t row, size_t col) override { return m_matrix(row, col); }

			IMatrix<T>* copy() const override {
				auto result = new DenseMatrixWrapper<T>(this->rows(), this->cols());
				for (size_t i = 0; i < result->rows(); i++) {
					for (size_t j = 0; j < result->cols(); j++) {
						result->operator()(i, j) = operator()(i, j);
					}
				}
				return result;
			}
		};

		template<Number T>
		class TransposedMatrixWrapper : public IMatrix<T> {
		private:
			IMatrix<T>* m_matrix;

		public:
			TransposedMatrixWrapper(IMatrix<T>* matrix) : m_matrix(matrix) {}

			size_t rows() const override { return m_matrix->cols(); }
			size_t cols() const override { return m_matrix->rows(); }

			const T& operator()(size_t row, size_t col) const override { return m_matrix->operator()(col, row); }
			T& operator()(size_t row, size_t col) override {
				return m_matrix->operator()(col, row);
			}

			IMatrix<T>* copy() const override {
				auto result = new DenseMatrixWrapper<T>(this->rows(), this->cols());
				for (size_t i = 0; i < result->rows(); i++) {
					for (size_t j = 0; j < result->cols(); j++) {
						result->operator()(i, j) = operator()(i, j);
					}
				}
				return result;
			}
		};
	}
}