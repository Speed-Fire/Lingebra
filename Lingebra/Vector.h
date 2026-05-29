#pragma once

#include <vector>
#include "LingebraConcepts.h"

namespace lingebra {

	template<Number T>
	class Vector {
	public:
		using value_type = T;

	private:
		std::vector<T> m_vector;
		size_t m_size;

	public:
		Vector(size_t size) : m_size(size), m_vector(size) {}

		size_t size() const { return m_size; }
		T& operator()(size_t index) { return m_vector[index]; }
		const T& operator()(size_t index) const { return m_vector[index]; }
	};

	template<Number T>
	Vector<T> make_vector(size_t size) {
		return Vector(size);
	}

	template<Number T>
	Vector<T> make_vector(size_t size, T filling) {
		Vector<T> result = Vector<T>(size);
		for (size_t i = 0; i < size; i++)
			result(i) = filling;
		return result;
	}

	template<Number T>
	Vector<T> make_vector(const std::initializer_list<T>& data) {
		size_t size = data.size();
		Vector<T> vector = Vector<T>(size);
		size_t i = 0;
		for (auto& elem : data) {
			vector(i++) = elem;
		}
		return vector;
	}
}