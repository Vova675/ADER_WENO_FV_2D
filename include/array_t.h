#ifndef ARRAY_H_INCLUDED
#define ARRAY_H_INCLUDED

#include <vector>
#include <malloc.h>

class Array_t
{
public:
	Array_t() noexcept
	{}

	/*Array_t(const std::size_t size) noexcept
		:	data_v_(size)
		,	data_{data_v_.data()}
		,	size_{size}
	{
		//data_ = static_cast<floating_point_t*>(std::malloc(size_ * sizeof(floating_point_t)));
		init();
	}*/

	Array_t(const std::size_t size) noexcept
		:	size_{size}
	{
		#ifdef USE_SIMPLE_IMPL_NOOPT
		data_ = static_cast<floating_point_t*>(std::aligned_alloc(sizeof(floating_point_t), size_ * sizeof(floating_point_t)));
		#endif
		#ifdef USE_SIMPLE_IMPL_OPT
		data_ = static_cast<floating_point_t*>(std::aligned_alloc(sizeof(floating_point_t), size_ * sizeof(floating_point_t)));
		#endif
		std::fill(data_, data_ + size_, static_cast<floating_point_t>(0.0));
	}

	Array_t(const Array_t& other) noexcept
		:	size_{other.size_}
	{
		std::copy_n(other.data_, size_, data_);
	}

	~Array_t(){
		#ifdef USE_SIMPLE_IMPL_OPT
		std::free(data_);
		#endif
		#ifdef USE_SIMPLE_IMPL_NOOPT
		std::free(data_);
		#endif
		data_ = nullptr;
		size_ = 0;
	}

	Array_t& operator=(const Array_t& other) noexcept
	{
		if (&other != this) {
			size_ = other.size_;
			std::copy_n(other.data_, size_, data_);
		}

		return *this;
	}

	floating_point_t* get_ptr() noexcept{
		assert(data_ != nullptr);
		return data_;
	}

	const floating_point_t* get_ptr() const noexcept{
		assert(data_ != nullptr);
		return data_;
	}

	floating_point_t* get_ptr(const std::size_t index) noexcept{
		assert(index < size_);
		return &data_[index];
	}

	const floating_point_t* get_ptr(const std::size_t index) const noexcept{
		assert(index < size_);
		return &data_[index];
	}

	floating_point_t& operator[](const std::size_t index) noexcept{
		assert(index < size_);
		return *get_ptr(index);
	}

	const floating_point_t& operator[](const std::size_t index) const noexcept{
		assert(index < size_);
		return *get_ptr(index);
	}

	std::size_t get_size(){
		return size_;
	}
	
private:
	floating_point_t* data_ = nullptr;
	std::size_t size_;
};


#endif