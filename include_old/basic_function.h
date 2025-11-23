#ifndef BASIC_FUNCTION_H_INCLUDED
#define BASIC_FUNCTION_H_INCLUDED

#include <cmath>

void Malloc(floating_point_t* restrict &data, const std::size_t size);
void Zeros(floating_point_t* restrict &data, const std::size_t size);
int reading_file(const char file_name[], floating_point_t* array, const std::size_t size);
template<std::size_t dims_amount>
std::size_t get_disp(const std::size_t (&dims)[dims_amount]);
template<std::size_t dims_amount>
void print_1D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount]);
template<std::size_t dims_amount>
void print_2D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount]);
template<std::size_t dims_amount>
void print_3D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount]);
template<std::size_t dims_amount>
void print_4D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount]);
template<std::size_t dims_amount>
void printf_primitive_variables(const floating_point_t* restrict cv_data, const std::size_t (&dims)[dims_amount]);


void Malloc(floating_point_t* restrict &data, const std::size_t size)
{
	//data = new floating_point_t[size];
	data = static_cast<floating_point_t*>(std::malloc(size * sizeof(floating_point_t)));
	for(std::size_t i = 0;i < size;i++) {data[i] = static_cast<floating_point_t>(0.0);}
}

void Zeros(floating_point_t* restrict &data, const std::size_t size)
{
	for(std::size_t i = 0;i < size;i++) {data[i] = static_cast<floating_point_t>(0.0);}
}

template<std::size_t dims_amount>
std::size_t get_disp(const std::size_t (&dims)[dims_amount])
{
	std::size_t disp = 1.0;
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		disp *= dims[i];
	}

	return disp;
}

template<std::size_t dims_amount>
void print_1D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount])
{
	nd_array_data_t nd_array{data, dims};
	std::printf("dims:{");
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		std::printf("%zu", dims[i]);
		if(i != dims_amount-1)
		{
			std::printf(", ");
		}
	}
	std::printf("}\n");
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		std::printf("%zu \t", dims[i]);
	}
	std::printf("\n");
	for(std::size_t i = 0;i < dims[0];i++)
	{
		std::printf(FP_PRINTF_FLAG, nd_array[{i}]);
	}
	std::printf("\n");
}

template<std::size_t dims_amount>
void print_2D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount])
{
	nd_array_data_t nd_array{data, dims};
	std::printf("dims:{");
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		std::printf("%zu", dims[i]);
		if(i != dims_amount-1)
		{
			std::printf(", ");
		}
	}
	std::printf("}\n");
	for(std::size_t i = 0;i < dims[0];i++)
	{
		for(std::size_t j = 0;j < dims[1];j++)
		{
			std::printf(FP_PRINTF_FLAG, nd_array[{i, j}]);
		}
		std::printf("\n");
	}
	std::printf("\n");
}

template<std::size_t dims_amount>
void print_3D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount])
{
	nd_array_data_t nd_array{data, dims};
	std::printf("dims:{");
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		std::printf("%zu", dims[i]);
		if(i != dims_amount-1)
		{
			std::printf(", ");
		}
	}
	std::printf("}\n");
	for(std::size_t i = 0;i < dims[0];i++)
	{
		for(std::size_t j = 0;j < dims[1];j++)
		{
			for(std::size_t k = 0;k < dims[2];k++)
			{
				std::printf(FP_PRINTF_FLAG, nd_array[{i, j, k}]);
			}
			std::printf("\n");
		}
		std::printf("\n");
	}
	std::printf("\n");
}

template<std::size_t dims_amount>
void print_4D_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount])
{
	nd_array_data_t nd_array{data, dims};
	std::printf("dims:{");
	for(std::size_t i = 0;i < dims_amount;i++)
	{
		std::printf("%zu", dims[i]);
		if(i != dims_amount-1)
		{
			std::printf(", ");
		}
	}
	std::printf("}\n");
	for(std::size_t i = 0;i < dims[0];i++)
	{
		for(std::size_t j = 0;j < dims[1];j++)
		{
			for(std::size_t k = 0;k < dims[2];k++)
			{
				for(std::size_t l = 0;l < dims[3];l++)
				{
					std::printf(FP_PRINTF_FLAG, nd_array[{i, j, k, l}]);
				}
				std::printf("\n");
			}
			std::printf("\n");
		}
		std::printf("\n");
	}
	std::printf("\n");
}

template<std::size_t dims_amount>
void print_nd_array(const floating_point_t* restrict data, const std::size_t (&dims)[dims_amount])
{
	switch(dims_amount)
	{
	case 1:
		printf_1D_array(data, dims);
		break;
	case 2:
		printf_2D_array(data, dims);
		break;
	case 3:
		printf_3D_array(data, dims);
		break;
	case 4:
		printf_4D_array(data, dims);
		break;
	default:
		break;
	}
}

template<std::size_t dims_amount>
void printf_primitive_variables(const floating_point_t* restrict cv_data, const std::size_t (&dims)[dims_amount])
{
	nd_array_data_t cv_array{cv_data, dims};
	for(std::size_t i = 0;i < dims[0];i++)
	{
		Primitive_variables_t cell_data = get_primitive_variables(cv_array.get_subarray({i}).get_ptr());
		std::printf("%lf\t%lf\t%lf\n", cell_data.rho, cell_data.u, cell_data.p);
	}
	std::printf("\n");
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
	//std::printf("\n");

	fclose(file);
	file = nullptr;

	return 0;
}






#endif