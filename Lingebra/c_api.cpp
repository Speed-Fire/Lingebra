#include "pch.h"
#include "c_api.h"

#include <memory>

#include "MatrixStorage.h"
#include "MatrixWrappers.h"
#include "TransposedMatrix.h"

#include "Vector.h"
#include "VectorOperations.h"
#include "MatrixOperations.h"
#include "MatrixView.h"
#include "VectorView.h"
#include "copying.h"
#include "MatrixVectorOperations.h"

static lingebra::capi::MatrixStorage<double> g_matrices;

size_t lingebra::capi::CreateMatrix(size_t rows, size_t cols)
{
    std::unique_ptr<lingebra::capi::IMatrix<double>> ptr =
        std::unique_ptr<lingebra::capi::IMatrix<double>>(std::make_unique<lingebra::capi::DenseMatrixWrapper<double>>(rows, cols).release());
    size_t id = g_matrices.add(std::move(ptr));

    return id;
}

void lingebra::capi::DeleteMatrix(size_t id)
{
    g_matrices.remove(id);
}

size_t lingebra::capi::Transpose(size_t id)
{
    std::unique_ptr<lingebra::capi::IMatrix<double>> ptr =
        std::unique_ptr<lingebra::capi::IMatrix<double>>(std::make_unique<lingebra::capi::TransposedMatrixWrapper<double>>(&g_matrices[id]).release());
    size_t nid = g_matrices.add(std::move(ptr));

    return nid;
}

void test() {
    lingebra::DenseMatrix<double> a = lingebra::DenseMatrix<double>(10, 10);
    auto b = lingebra::transpose(a);
    a(4, 4) = 6;
    b(5, 6) = 4;
    //auto c = b.copy();

    lingebra::Vector<double> vec1 = lingebra::Vector<double>(3);
    lingebra::Vector<int> vec2 = lingebra::Vector<int>(3);

    double dotprod = lingebra::dot_product(vec1, vec2);
    auto vec3 = lingebra::cross_product_3(vec1, vec2);

    auto v4 = lingebra::subtract_vectors(vec1, vec2);
    auto v5 = lingebra::divide_vector_scalar(vec1, 6);

    auto mat = lingebra::as_column_matrix(vec1);
    double val = mat(0, 0);

    auto vecv = lingebra::get_matrix_col(a, 1);
    auto vl2 = vecv(5);

    auto mult = lingebra::multiply_matrices(a, b);

    auto g = lingebra::DenseMatrix<int>(10, 10);
    auto h = lingebra::transpose(g);

    auto mult2 = lingebra::multiply_matrices(a, lingebra::transpose(g));
    auto mult3 = lingebra::multiply_matrix_vector(a, vec1);
}