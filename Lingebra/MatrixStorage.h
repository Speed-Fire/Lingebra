#pragma once

#include <vector>
#include <memory>
#include "MatrixWrappers.h"
#include "LingebraConcepts.h"

namespace lingebra {

	namespace capi {

		template<Number T>
		class MatrixStorage {
		private:
			std::vector<std::unique_ptr<IMatrix<T>>> m_matrices;

		public:
			size_t add(std::unique_ptr<IMatrix<T>> matrix) {
				m_matrices.push_back(std::move(matrix));
				return m_matrices.size() - 1;
			}

			void remove(size_t id) {
				m_matrices[id].reset();
			}

			IMatrix<T>& operator[](size_t id) {
				return *m_matrices[id].get();
			}
		};
	}
}