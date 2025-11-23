#ifndef ND_ARRAY_DATA_H_INCLUDED
#define ND_ARRAY_DATA_H_INCLUDED

#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <algorithm>

template<
	typename T,
	std::size_t dims_amount
>
class nd_array_data_t
{
public:

	nd_array_data_t() = default;

	nd_array_data_t
		(const nd_array_data_t<T, dims_amount>& other) noexcept
		:	data_{other.data_}
	{
		using std::copy_n;
		using std::cbegin;
		using std::begin;

		copy_n(
			cbegin(other.dims_), 
			dims_amount, 
			begin(dims_)
		);

		copy_n(
			cbegin(other.disps_), 
			dims_amount, 
			begin(disps_)
		);
	}

	nd_array_data_t
		(nd_array_data_t<T, dims_amount>&& other) noexcept
		:	data_{std::move(other.data_)}
	{
		using std::move;
		using std::begin;
		using std::end;

		move(
			begin(other.dims_), 
			end(other.dims_),
			begin(dims_)
		);

		move(
			begin(other.disps_), 
			end(other.disps_), 
			begin(disps_)
		);
	}

	nd_array_data_t
		(T* data, const std::size_t (&dims)[dims_amount]) noexcept
		:	data_{data}
	{
		using std::copy_n;
		using std::cbegin;
		using std::begin;

		using std::exclusive_scan;
		using std::crbegin;
		using std::crend;
		using std::rbegin;
		using std::multiplies;

		copy_n(cbegin(dims), dims_amount, begin(dims_));

		exclusive_scan(
			crbegin(dims_), 
			crend(dims_), 
			rbegin(disps_), 
			static_cast<std::size_t>(1), 
			multiplies{}
		);
	}

	~nd_array_data_t() = default;

	nd_array_data_t<T, dims_amount>& operator=
		(const nd_array_data_t<T, dims_amount>& other) noexcept
	{
		if (this != &other) {
			data_ = other.data_;

			using std::copy_n;
			using std::cbegin;
			using std::begin;

			copy_n(
				cbegin(other.dims_), 
				dims_amount, 
				begin(dims_)
			);

			copy_n(
				cbegin(other.disps_), 
				dims_amount, 
				begin(disps_)
			);
		}	

		return *this;
	}

	nd_array_data_t<T, dims_amount>& operator=
		(nd_array_data_t<T, dims_amount>&& other) noexcept
	{
		if (this != &other) {
			data_ = std::move(other.data_);

			using std::move;
			using std::begin;
			using std::end;

			move(
				begin(other.dims_), 
				end(other.dims_), 
				begin(dims_)
			);

			move(
				begin(other.disps_), 
				end(other.disps_), 
				begin(disps_)
			);
		}

		return *this;
	}

	nd_array_data_t<T, dims_amount>& copy_other_array
		(const nd_array_data_t<T, dims_amount>& other) noexcept
	{
		if (this != &other) {

			using std::copy_n;
			using std::cbegin;
			using std::cend;
			using std::begin;

			copy_n(
				cbegin(other.dims_), 
				dims_amount, 
				begin(dims_)
			);

			copy_n(
				cbegin(other.disps_), 
				dims_amount, 
				begin(disps_)
			);

			const std::size_t elements_amount =
				std::accumulate(
					cbegin(other.dims_),
					cend(other.dims_),
					static_cast<std::size_t>(1),
					std::multiplies{}
				);

			copy_n(
				cbegin(other.data_), 
				elements_amount, 
				begin(data_)
			);
		}	

		return *this;
	}

	const T* get_ptr(const std::size_t (&inds)[dims_amount]) const noexcept
	{
		assert(data_ != nullptr);
		for(std::size_t i = 0; i < dims_amount; i++){
			assert(inds[i] >= 0 && inds[i] < dims_[i]);
		}
		const std::size_t disp = get_disp(inds);
		//std::printf("%zu\t",disp);
		return &data_[disp];
	}

	T* get_ptr(const std::size_t (&inds)[dims_amount]) noexcept
	{
		assert(data_ != nullptr);
		for(std::size_t i = 0; i < dims_amount; i++){
			assert(inds[i] >= 0 && inds[i] < dims_[i]);
		}
		const std::size_t disp = get_disp(inds);
		//std::printf("%zu\t", disp);
		return &data_[disp];
	}

	const T* get_ptr() const noexcept
	{
		assert(data_ != nullptr);
		return data_;
	}

	T* get_ptr() noexcept
	{
		assert(data_ != nullptr);
		return data_;
	}

	const T& operator[](const std::size_t (&inds)[dims_amount]) const noexcept
	{
		assert(data_ != nullptr);
		return *get_ptr(inds);
	}

	T& operator[](const std::size_t (&inds)[dims_amount]) noexcept
	{
		return *get_ptr(inds);
	}

	template<std::size_t outer_dims_amount>
	nd_array_data_t<T, dims_amount - outer_dims_amount>
		get_subarray(const std::size_t (&inds)[outer_dims_amount]) noexcept
	{
		constexpr std::size_t 
			inner_dims_amount = dims_amount - outer_dims_amount;

		using std::cbegin;
		using std::cend;
		using std::inner_product;

		const std::size_t disp =
			inner_product(
				cbegin(inds), 
				cend(inds), 
				cbegin(disps_), 
				static_cast<std::size_t>(0)
			);

		std::size_t subarray_dims[inner_dims_amount];

		using std::copy_n;
		using std::begin;

		copy_n(
			cbegin(dims_) + outer_dims_amount,
			inner_dims_amount,
			begin(subarray_dims)
		);

		return {&data_[disp], subarray_dims};
	}

private:

	std::size_t get_disp(const std::size_t (&inds)[dims_amount]) noexcept
	{
		using std::cbegin;
		using std::cend;
		using std::inner_product;

		const std::size_t disp =
			inner_product(
				cbegin(disps_), 
				cend(disps_), 
				cbegin(inds), 
				static_cast<std::size_t>(0)
			);

		return disp;
	}

private:

	T* data_ = nullptr;
	
	std::size_t dims_[dims_amount];
	std::size_t disps_[dims_amount];

};

#endif