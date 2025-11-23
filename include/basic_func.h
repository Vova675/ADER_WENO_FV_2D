#ifndef BASIC_FUNC_H_INCLUDED
#define BASIC_FUNC_H_INCLUDED

template<std::size_t dims_amount>
std::size_t get_disp(const std::size_t (&dims)[dims_amount]);
int reading_file(const char file_name[], floating_point_t* array, const std::size_t size);
constexpr std::size_t get_dofs(const std::size_t degree) noexcept;
void Zeros(floating_point_t* restrict &data, const std::size_t size);

constexpr std::size_t get_dofs(const std::size_t degree) noexcept
{
	return degree + 1;
}

template<std::size_t dims_amount>
std::size_t get_disp(const std::size_t (&dims)[dims_amount])
{
	std::size_t disp = 1;
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		disp *= dims[i];
	}

	return disp;
}

int reading_file(const char file_name[], floating_point_t* array, const std::size_t size)
{
	FILE* file = fopen(file_name, "r");
	if(file == nullptr)
	{
		std::printf("error when opening file: %s \n", file_name);
		exit(-1);
	}

	for(std::size_t i = 0;i < size;i++)
	{
		const int coorect_scanf_reading = std::fscanf(file, FP_SCANF_FLAG, &array[i]);
		if (coorect_scanf_reading != 1){ 
			exit(-1);
		}
	}

	fclose(file);
	file = nullptr;

	return 0;
}

void zeros(floating_point_t* data, const std::size_t size)
{
	std::fill(data, data+size, 0.0);
	//for(std::size_t i = 0;i < size;i++) {data[i] = static_cast<floating_point_t>(0.0);}
}

#endif