// TestProject.cpp : Этот файл содержит функцию "main". Здесь начинается и заканчивается выполнение программы.
//

#include <iostream>
#include <string>
#include <iomanip>

#include "lingebra.h"

template<lingebra::ReadonlyVector Vec>
void print_vector(const Vec& vector);

template<lingebra::ReadonlyMatrix Mat>
void print_matrix(const Mat& matrix);

template<lingebra::ReadonlyMatrix Mat>
void print_matrix(const Mat& matrix, const std::vector<size_t>& pivots);

int main()
{
    auto matrix = lingebra::make_matrix<double>(
        { 
            {1,  2,  3,  4,  5} ,
            {6,  7,  7,  7,  10},
            {11, 12, 13, 14, 1},
            {16, 87, -18, 19, 20},
            {21, 22, 23, -24, 25 } 
        });

    std::cout << "Input matrix:" << std::endl << std::endl;
    print_matrix(matrix);
    std::cout << std::endl << std::endl << std::endl;

    auto lu_v = lingebra::lu_decompose(matrix);

    if (!lu_v.has_value())
        return 0;
    auto& lu = lu_v.value();

    auto multpiv = lingebra::reconstruct_from_lu(lu);
    std::cout << "Ressurected matrix pivoted:" << std::endl << std::endl;
    print_matrix(multpiv);
    std::cout << std::endl << std::endl << std::endl;

    auto inv = lingebra::invert_matrix(lu);
    std::cout << "Inverted matrix:" << std::endl << std::endl;
    print_matrix(inv);
    std::cout << std::endl << std::endl << std::endl;

    auto id = lingebra::multiply_matrices(matrix, inv);
    lingebra::filter_zeroes_inplace(id);
    std::cout << "Identity matrix:" << std::endl << std::endl;
    print_matrix(id);
    std::cout << std::endl << std::endl << std::endl;

    auto vec1 = lingebra::make_vector<double>({ 2, 7, -45, 9, 0 });
    auto sol1 = lingebra::solve(lu, vec1);
    std::cout << "Solution 1:" << std::endl << std::endl;
    print_vector(sol1);
    std::cout << std::endl << std::endl << std::endl;

    auto vec2 = lingebra::make_vector<int>({ 3, 7, -45, 9, 0 });
    auto sol2 = lingebra::solve(lu, vec2);
    std::cout << "Solution 2:" << std::endl << std::endl;
    print_vector(sol2);
    std::cout << std::endl << std::endl << std::endl;

    double cond_num = lingebra::row_norm(matrix) * lingebra::row_norm(inv);
    std::cout << "Condition number:" << std::endl << std::endl;
    std::cout << "\t\t" << cond_num << std::endl;
    std::cout << std::endl << std::endl << std::endl;

    auto q = lingebra::make_matrix<double>(
        {
            {std::sqrt(3) / 3, -std::sqrt(6) / 3, 0},
            {std::sqrt(3) / 3, std::sqrt(6) / 6, -std::sqrt(2) / 2},
            {std::sqrt(3) / 3, std::sqrt(6) / 6, std::sqrt(2) / 2}
        }
    );

    auto r = lingebra::make_matrix<double>(
        {
            {std::sqrt(3), 2 * std::sqrt(3) / 3, std::sqrt(3) / 3},
            {0, std::sqrt(6) / 3, std::sqrt(6) / 6},
            {0, 0, std::sqrt(2) / 2}
        }
    );

    auto a = lingebra::multiply_matrices(q, r);
    lingebra::filter_zeroes_inplace(a);
    std::cout << "Gram-Schmidt test:" << std::endl << std::endl;
    print_matrix(a);
    std::cout << std::endl << std::endl << std::endl;
}

template<lingebra::ReadonlyVector Vec>
void print_vector(const Vec& vector) {
    size_t maxWidth = 0;
    for (size_t i = 0; i < vector.size(); i++) {
        size_t width = std::to_string(vector(i)).length();
        if (width > maxWidth) maxWidth = width;
    }

    for (size_t i = 0; i < vector.size(); i++) {
        std::cout << std::setw(maxWidth + 1) << vector(i);
    }
    std::cout << std::endl;
}

template<lingebra::ReadonlyMatrix Mat>
void print_matrix(const Mat& matrix)
{
    size_t maxWidth = 0;
    for (size_t i = 0; i < matrix.rows(); i++) {
        for (size_t j = 0; j < matrix.cols(); j++) {
            size_t width = std::to_string(matrix(i, j)).length();
            if (width > maxWidth) maxWidth = width;
        }
    }

    for (size_t i = 0; i < matrix.rows(); i++) {
        for (size_t j = 0; j < matrix.cols(); j++) {
            std::cout << std::setw(maxWidth + 1) << matrix(i, j);
        }
        std::cout << std::endl;;
    }
}

template<lingebra::ReadonlyMatrix Mat>
void print_matrix(const Mat& matrix, const std::vector<size_t>& pivots)
{
    size_t maxWidth = 0;
    for (size_t i = 0; i < matrix.rows(); i++) {
        for (size_t j = 0; j < matrix.cols(); j++) {
            size_t width = std::to_string(matrix(i, j)).length();
            if (width > maxWidth) maxWidth = width;
        }
    }

    // вывод
    for (size_t i = 0; i < matrix.rows(); i++) {
        for (size_t j = 0; j < matrix.cols(); j++) {
            std::cout << std::setw(maxWidth + 1) << matrix(pivots[i], j);
        }
        std::cout << std::endl;;
    }
}