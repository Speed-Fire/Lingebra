#pragma once

#include "LingebraConcepts.h"

#include "DenseMatrix.h"

#include <type_traits>
#include <stdexcept>

namespace lingebra {

	static const size_t c_m_multiply_bj_tile = 64;
	static const size_t c_m_multiply_bk_tile = 32;

	template<MutableMatrix Mat1, ReadonlyMatrix Mat2>
	void add_matrices_inplace(Mat1& matrix1, const Mat2& matrix2) {
		if (matrix1.rows() != matrix2.rows() || matrix1.cols() != matrix2.cols()) {
			throw std::runtime_error("Matrices must have the same size.");
		}
		using common = typename Mat1::value_type;
		size_t rows = matrix1.rows(), cols = matrix1.cols();

		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				matrix1(i, j) += (common)matrix2(i, j);
			}
		}
	}

	template<ReadonlyMatrix Mat1, ReadonlyMatrix Mat2>
	auto add_matrices(const Mat1& matrix1, const Mat2& matrix2) {
		if (matrix1.rows() != matrix2.rows() || matrix1.cols() != matrix2.cols()) {
			throw std::runtime_error("Matrices must have the same size.");
		}
		using common = std::common_type_t<typename Mat1::value_type, typename Mat2::value_type>;
		DenseMatrix<common> result = copy<Mat1, common>(matrix1);
		add_matrices_inplace(result, matrix2);
		return result;
	}

	template<MutableMatrix Mat1, ReadonlyMatrix Mat2>
	void subtract_matrices_inplace(Mat1& matrix1, const Mat2& matrix2) {
		if (matrix1.rows() != matrix2.rows() || matrix1.cols() != matrix2.cols()) {
			throw std::runtime_error("Matrices must have the same size.");
		}
		using common = typename Mat1::value_type;
		size_t rows = matrix1.rows(), cols = matrix1.cols();

		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				matrix1(i, j) -= (common)matrix2(i, j);
			}
		}
	}

	template<ReadonlyMatrix Mat1, ReadonlyMatrix Mat2>
	auto subtract_matrices(const Mat1& matrix1, const Mat2& matrix2) {
		if (matrix1.rows() != matrix2.rows() || matrix1.cols() != matrix2.cols()) {
			throw std::runtime_error("Matrices must have the same size.");
		}
		using common = std::common_type_t<typename Mat1::value_type, typename Mat2::value_type>;
		auto result = copy<Mat1, common>(matrix1);
		subtract_matrices_inplace(result, matrix2);
		return result;
	}

	template<MutableMatrix Mat, Number T>
	void multiply_matrix_scalar_inplace(Mat& matrix, const T& scalar) {
		using mtype = typename Mat::value_type;
		size_t rows = matrix.rows(), cols = matrix.cols();
		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				matrix(i, j) *= (mtype)scalar;
			}
		}
	}

	template<ReadonlyMatrix Mat, Number T2>
	auto multiply_matrix_scalar(const Mat& matrix, const T2& scalar) {
		using common = std::common_type_t<typename Mat::value_type, T2>;
		DenseMatrix<common> mat = copy<Mat, common>(matrix);
		multiply_matrix_scalar(mat, scalar);
		return mat;
	}

	template<MutableMatrix Mat1, ReadonlyMatrix Mat2>
	auto multiply_sqmatrices_inplace(Mat1& matrix1, const Mat2& matrix2){
		if (matrix1.rows() != matrix2.rows() || matrix1.cols() != matrix2.cols() || matrix1.rows() != matrix2.cols()) {
			throw std::runtime_error("Matrices must be square and the same size..");
		}
		using common = typename Mat1::value_type;
		
		size_t length = matrix1.cols();
		size_t rows = matrix1.rows(), cols = matrix2.cols();

		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				result(i, j) = 0;
			}

			// tiling
			for (size_t kk = 0; kk < length; kk += c_m_multiply_bk_tile) {
				for (size_t jj = 0; jj < cols; jj += c_m_multiply_bj_tile) {

					for (size_t k = kk; k < std::min(kk + c_m_multiply_bk_tile, length); k++) {
						for (size_t j = kk; j < std::min(jj + c_m_multiply_bj_tile, cols); j++) {
							result(i, j) += (common)matrix1(i, k) * (common)matrix2(k, j);
						}
					}
				}
			}
		}
		return result;
	}

	template<ReadonlyMatrix Mat1, ReadonlyMatrix Mat2>
	auto multiply_matrices(const Mat1& matrix1, const Mat2& matrix2) {
		using common = std::common_type_t<typename Mat1::value_type, typename Mat2::value_type>;

		if (matrix1.cols() != matrix2.rows()) {
			throw std::runtime_error("Matrix1's column count must equal matrix2's row count.");
		}

		size_t length = matrix1.cols();
		size_t rows = matrix1.rows(), cols = matrix2.cols();
		auto result = DenseMatrix<common>(rows, cols);

		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				result(i, j) = 0;
			}

			// tiling
			for (size_t kk = 0; kk < length; kk += c_m_multiply_bk_tile) {
				for (size_t jj = 0; jj < cols; jj += c_m_multiply_bj_tile) {

					for (size_t k = kk; k < std::min(kk + c_m_multiply_bk_tile, length); k++) {
						for (size_t j = kk; j < std::min(jj + c_m_multiply_bj_tile, cols); j++) {
							result(i, j) += (common)matrix1(i, k) * (common)matrix2(k, j);
						}
					}
				}
			}
		}
		return result;
	}

	template<MutableMatrix Mat>
	void filter_zeroes_inplace(Mat& matrix, size_t epsmone = 100000) {
		size_t rows = matrix.rows();
		size_t cols = matrix.cols();

		using T = typename Mat::value_type;
		T epsilon = T(5) / T(epsmone);

		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				T val = number_traits<T>::abs(matrix(i, j));
				if (val < epsilon) {
					matrix(i, j) = T(0);
				}
			}
		}
	}

	template<ReadonlyMatrix Mat>
	auto column_norm(const Mat& matrix) {
		using T = typename Mat::value_type;
		size_t rows = matrix.rows();
		size_t cols = matrix.cols();
		T max = T(0);
		bool f = true;
		for (size_t j = 0; j < cols; j++) {
			T sum = T(0);
			for (size_t i = 0; i < rows; i++) {
				sum += matrix(i, j);
			}

			if (f)
				max = sum;
			else
				max = number_traits<T>::max(sum, max);
		}
		return max;
	}

	template<ReadonlyMatrix Mat>
	auto row_norm(const Mat& matrix) {
		using T = typename Mat::value_type;
		size_t rows = matrix.rows();
		size_t cols = matrix.cols();
		T max = T(0);
		bool f = true;
		for (size_t i = 0; i < rows; i++) {
			T sum = T(0);
			for (size_t j = 0; j < cols; j++) {
				sum += matrix(i, j);
			}

			if (f)
				max = sum;
			else
				max = number_traits<T>::max(sum, max);
		}
		return max;
	}

	template<ReadonlyMatrix Mat>
	auto frobenius_norm(const Mat& matrix) {
		using T = typename Mat::value_type;
		size_t rows = matrix.rows();
		size_t cols = matrix.cols();
		T norm = T(0);
		for (size_t i = 0; i < rows; i++) {
			for (size_t j = 0; j < cols; j++) {
				norm += matrix(i, j) * matrix(i, j);
			}
		}
		return number_traits<T>::sqrt(norm);
	}
}