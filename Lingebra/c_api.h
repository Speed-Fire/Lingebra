#pragma once

namespace lingebra {

	namespace capi {


		extern "C" {
			__declspec(dllexport) size_t CreateMatrix(size_t rows, size_t cols);
			__declspec(dllexport) void DeleteMatrix(size_t id);
			__declspec(dllexport) size_t Transpose(size_t id);
		}
	}
}