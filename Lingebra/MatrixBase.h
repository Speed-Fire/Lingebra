#pragma once

namespace lingebra {

	template<typename Derived>
	class MatrixBase {
	public:
		size_t rows() const {
			return static_cast<const Derived*>(this)->rows();
		}

		size_t cols() const {
			return static_cast<const Derived*>(this)->cols();
		}

		const auto& operator()(size_t row, size_t col) const {
			return static_cast<const Derived*>(this)->operator()(row, col);
		}

		auto& operator()(size_t row, size_t col) {
			return static_cast<const Derived*>(this)->operator()(row, col);
		}
	};
}