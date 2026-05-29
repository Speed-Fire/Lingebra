#pragma once

#include "LingebraConcepts.h"
#include "DenseMatrix.h"
#include "Vector.h"

#include <stdexcept>
#include <vector>
#include <optional>
#include <type_traits>

namespace lingebra {

	namespace lu {

		static const size_t c_lu_b_size = 8;
		static const double c_lu_epsilon = 0.5e-4;
	}

	template<Number T>
	class LUDecomposition;

	template<ReadonlyMatrix Mat>
	std::optional<LUDecomposition<typename Mat::value_type>> lu_decompose(const Mat& matrix);

#pragma region classes

	template<Number T>
	class LMatrixView {
	public:
		using value_type = T;

	private:
		const DenseMatrix<T> m_lu;

		LMatrixView(const DenseMatrix<T>& lu) : m_lu(lu) {}
		friend class LUDecomposition<T>;

	public:
		size_t rows() const { return m_lu.rows(); }
		size_t cols() const { return m_lu.cols(); }

		const T& operator()(size_t row, size_t col) const {
			if (row == col) return T(1);
			if (row > col) return m_lu(row, col);
			return T(0);
		}
	};

	template<Number T>
	class UMatrixView {
	public:
		using value_type = T;

	private:
		const DenseMatrix<T> m_lu;

		UMatrixView(const DenseMatrix<T>& lu) : m_lu(lu) {}
		friend class LUDecomposition<T>;

	public:

		size_t rows() const { return m_lu.rows(); }
		size_t cols() const { return m_lu.cols(); }

		const T& operator()(size_t row, size_t col) const {
			if (row <= col) return m_lu(row, col);
			return T(0);
		}
	};

	template<Number T>
	class LUDecomposition {
	public:
		using value_type = T;

	private:
		std::vector<size_t> m_pivots;
		DenseMatrix<T> m_lu;

		LUDecomposition(DenseMatrix<T>&& lu, std::vector<size_t>&& pivots) :
			m_lu(std::move(lu)), m_pivots(std::move(pivots)) { }

		template<ReadonlyMatrix Mat>
		friend std::optional<LUDecomposition<typename Mat::value_type>> lu_decompose(const Mat& matrix);

	public:

		LMatrixView<value_type> getL() const { return LMatrixView(m_lu); }
		UMatrixView<value_type> getU() const { return UMatrixView(m_lu); }

		const std::vector<size_t>& getPivots() const { return m_pivots; }

		size_t rows() const { return m_lu.rows(); }
		size_t cols() const { return m_lu.cols(); }

		const T& operator()(size_t row, size_t col) const { return m_lu(row, col); }
	};

#pragma endregion

#pragma region LU computation

	namespace lu {

		template<ReadonlyMatrix Mat>
		static bool lu_panel(Mat& lu, std::vector<size_t>& perms, size_t size, size_t block, size_t edge);

		template<ReadonlyMatrix Mat>
		static void lu_row(Mat& lu, size_t size, size_t block, size_t edge);

		template<ReadonlyMatrix Mat>
		static void lu_column(Mat& lu, size_t size, size_t block, size_t edge);

		template<ReadonlyMatrix Mat>
		static void lu_inner(Mat& lu, size_t size, size_t block, size_t edge);

		template<ReadonlyMatrix Mat>
		static bool permutate(Mat& lu, std::vector<size_t>& pivots, size_t size, size_t edge, size_t col);
	}

	template<ReadonlyMatrix Mat>
	std::optional<LUDecomposition<typename Mat::value_type>> lu_decompose(const Mat& matrix) {
		if (matrix.rows() != matrix.cols()) {
			throw std::runtime_error("Matrix must be square.");
		}

		size_t size = matrix.rows();
		auto lu = copy(matrix);
		std::vector<size_t> pivots = std::vector<size_t>(size);
		for (size_t i = 0; i < size; i++) pivots[i] = i;

		size_t block_count = (size_t)std::ceil((double)size / (double)lu::c_lu_b_size);
		for (size_t i = 0; i < block_count; i++) {

			size_t edge = std::min(i * lu::c_lu_b_size + lu::c_lu_b_size, size);

			if (!lu::lu_panel(lu, pivots, size, i, edge)) {
				return std::nullopt;
			}

			// swap rows in remaining parts
			for (size_t k = i * lu::c_lu_b_size; k < edge; k++) {
				size_t p = pivots[k];
				if (p == k)
					continue;

				for (size_t j = edge; j < size; j++) {
					std::swap(lu(k, j), lu(p, j));
				}
			}

			lu::lu_row(lu, size, i, edge);
			lu::lu_column(lu, size, i, edge);
			lu::lu_inner(lu, size, i, edge);
		}

		return LUDecomposition(std::move(lu), std::move(pivots));
	}

	template<ReadonlyMatrix Mat>
	static bool lu::lu_panel(Mat& lu, std::vector<size_t>& perms, size_t size, size_t block, size_t edge) {
		for (size_t kk = block * c_lu_b_size; kk < edge; kk++) {
			if (!permutate(lu, perms, size, edge, kk)) {
				return false;
			}

			for (size_t i = kk + 1; i < size; i++) {
				lu(i, kk) /= lu(kk, kk);

				for (size_t j = kk + 1; j < edge; j++) {
					lu(i, j) -= lu(i, kk) * lu(kk, j);
				}
			}
		}

		return true;
	}

	template<ReadonlyMatrix Mat>
	static void lu::lu_row(Mat& lu, size_t size, size_t block, size_t edge) {
		for (size_t i = block * c_lu_b_size; i < edge; i++) {
			for (size_t p = block * c_lu_b_size; p < i; p++) {
				const auto& num = lu(i, p);
				for (size_t j = edge; j < size; j++) {
					lu(i, j) -= num * lu(p, j);
				}
			}
		}
	}

	template<ReadonlyMatrix Mat>
	static void lu::lu_column(Mat& lu, size_t size, size_t block, size_t edge) {
		for (size_t i = edge; i < size; i++) {
			for (size_t j = block * c_lu_b_size; j < edge; j++) {
				for (size_t p = block * c_lu_b_size; p < j; p++) {
					lu(i, j) -= lu(i, p) * lu(p, j);
				}

				lu(i, j) /= lu(j, j);
			}
		}
	}

	template<ReadonlyMatrix Mat>
	static void lu::lu_inner(Mat& lu, size_t size, size_t block, size_t edge) {
		for (size_t ii = edge; ii < size; ii += c_lu_b_size) {
			size_t iedge = std::min(c_lu_b_size, size - ii);
			for (size_t jj = edge; jj < size; jj += c_lu_b_size) {
				size_t jedge = std::min(c_lu_b_size, size - jj);
				
				for (size_t i = ii; i < ii + iedge; i++) {
					for (size_t p = block * c_lu_b_size; p < edge; p++) {
						const auto& num = lu(i, p);
						for (size_t j = jj; j < jj + jedge; j++) {
							lu(i, j) -= num * lu(p, j);
						}
					}
				}
			}
		}
	}

	template<ReadonlyMatrix Mat>
	static bool lu::permutate(Mat& lu, std::vector<size_t>& pivots, size_t size, size_t edge, size_t col) {
		using T = typename Mat::value_type;
		size_t p = col;
		auto maxValue = number_traits<T>::abs(lu(col, col));
		for (size_t i = col + 1; i < size; i++) {
			if (number_traits<T>::abs(lu(i, col)) > maxValue) {
				maxValue = number_traits<T>::abs(lu(i, col));
				p = i;
			}
		}

		if (number_traits<T>::abs(lu(p, col)) < T(5) / T(100000)) {
			return false;
		}

		// swap rows in current block
		if (p != col) {
			for (size_t j = 0; j < edge; j++) {
				number_traits<T>::swap(lu(p, j), lu(col, j));
			}
		}
		pivots[col] = p;

		return true;
	}

#pragma endregion

#pragma region alghoritms

	template<Number T>
	T determinant(const LUDecomposition<T>& lu) {
		T determinant = lu.getPivots().size() % 2 == 0 ? T(1) : -T(1);
		for (size_t i = 0; i < lu.rows(); i++) {
			determinant *= lu(i, i);
		}

		return determinant;
	}

	template<MutableVector Vec, Number T>
	void solve_inplace(const LUDecomposition<T>& lu, Vec& b) {
		size_t size = lu.rows();

		if (size != b.size()) {
			throw std::runtime_error("Vector b must have the same size as LU decomposition.");
		}

		using TVec = typename Vec::value_type;

		auto& pivs = lu.getPivots();
		for (size_t i = 0; i < size; i++) {
			if (pivs[i] != i) {
				number_traits<TVec>::swap(b(i), b(pivs[i]));
			}
		}

		for (size_t i = 0; i < size; i++) {
			for (size_t j = 0; j < i; j++) {
				b(i) -= (TVec)(lu(i, j) * b(j));
			}
		}

		for (size_t i = size - 1;; i--) {
			for (size_t j = i + 1; j < size; j++) {
				b(i) -= (TVec)(lu(i, j) * b(j));
			}

			b(i) /= (TVec)(lu(i, i));

			if (i == 0)
				break;
		}
	}

	template<ReadonlyVector Vec, Number T>
	auto solve(const LUDecomposition<T>& lu, const Vec& b) {
		using common = std::common_type_t<T, typename Vec::value_type>;
		Vector<common> y = copy<Vec, common>(b);
		
		solve_inplace(lu, y);

		return y;
	}

	template<Number T>
	DenseMatrix<T> reconstruct_from_lu(const LUDecomposition<T>& lu) {
		DenseMatrix<T> matrix = multiply_matrices(lu.getL(), lu.getU());

		size_t size = lu.rows();
		auto& pivs = lu.getPivots();
		for (size_t i = size - 1;; i--) {
			if (pivs[i] != i) {
				for (size_t j = 0; j < size; j++) {
					number_traits<T>::swap(matrix(i, j), matrix(pivs[i], j));
				}
			}

			if (i == 0) break;
		}

		return matrix;
	}

	template<Number T>
	DenseMatrix<T> invert_matrix(const LUDecomposition<T>& lu) {
		size_t size = lu.rows();
		auto id = make_identity_matrix<T>(size);

		for (size_t i = 0; i < size; i++) {
			auto col = get_matrix_col(id, i);
			solve_inplace(lu, col);
		}

		return id;
	}

#pragma endregion
}