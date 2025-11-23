#include <iostream>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <string>

using floating_point_t = double;
#include "array_t.h"
#include "basic_func.h"

int test_array_t(){
	const std::size_t dims[] = {2, 2, 2};
	Array_t arr{get_disp(dims)};
	for(std::size_t i = 0; i < get_disp(dims); i++){
		arr1[i] += 1;
	}
	for(std::size_t i = 0; i < get_disp(dims); i++){
		assert(arr1[i] == 1);
	}
	std::printf("Test Array_t: complete;");
}

int test_reconstruction(){
	WENO_reconstruction_t reconstruction{};

	constexpr std::size_t degree = 2;
	constexpr std::size_t dofs = get_dofs(degree);
	constexpr std::size_t eqs = 4;	

	const Cells_amount_t inner_cells(3, 3);
	const Cells_amount_t interfaces_cells(inner_cells.x + 1, inner_cells.y + 1);

	constexpr std::size_t cv_ghost_cells = degree;	
	constexpr std::size_t interfaces_ghost_cells = 1;
	
	constexpr std::pair<floating_point_t, floating_point_t> limits_x = {0.0, 1.0};
	constexpr std::pair<floating_point_t, floating_point_t> limits_y = {0.0, 1.0};

	const floating_point_t dx = (limits_x.second - limits_x.first) / inner_cells.x;
	const floating_point_t dy = (limits_y.second - limits_y.first) / inner_cells.y;

	Parameters_t parameters(
		degree, 
		eqs, 
		cv_ghost_cells, 
		interfaces_ghost_cells, 
		inner_cells, 
		interfaces_cells, 
		limits_x, 
		limits_y, 
		dx, 
		dy);

	const std::size_t cv_dims[] = {
		parameters.inner_cells_amount.x + 2 * parameters.cv_ghost_cells,
		parameters.inner_cells_amount.y + 2 * parameters.cv_ghost_cells,
		parameters.eqs};
	Array_t cv_data(get_disp(cv_dims));
	nd_array_data_t cv_array{cv_data.get_ptr(), cv_dims};

	const std::size_t w_dims[] = {
		parameters.inner_cells_amount.x + 2 * parameters.interfaces_ghost_cells,
		parameters.inner_cells_amount.y + 2 * parameters.interfaces_ghost_cells,
		parameters.dofs,
		parameters.dofs,
		parameters.eqs};
	Array_t w_data(get_disp(w_dims));
	nd_array_data_t w{w_data.get_ptr(), w_dims};

	set_cv_initial_conditions(cv_data.get_ptr(), parameters);
	set_cv_boundary_conditions(cv_data.get_ptr(), parameters);

	reconstruction.set_solution(w_data, cv_data, parameters);

	floating_point_t* reconstruction_conserved_value = static_cast<floating_point_t*>(std::malloc(parameters.eqs * sizeof(floating_point_t)));
	for(std::size_t i = 0; i < parameters.inner_cells_amount.x; i++){
		for(std::size_t j = 0; j < parameters.inner_cells_amount.y; j++){
			std::printf("cell_num: %d, %d \n", i, j);
			for(std::size_t k = 0; k < eqs; k++)
			{
				reconstruction_conserved_value[k] = 0.0;
				for(std::size_t l = 0;l < dofs;l++)
				{	
					for(std::size_t m = 0;m < dofs;m++)
					{
						reconstruction_conserved_value[k] += 
							parameters.matrix.weight_data[l] * 
							parameters.matrix.weight_data[m] * 
							w[{i + parameters.interfaces_ghost_cells, j + parameters.interfaces_ghost_cells, l, m, k}];
					}
				}
			}
			for(std::size_t e = 0;e < eqs;e++)
			{
				std::printf("%.15lf \t", cv_array[{i + parameters.cv_ghost_cells, j + parameters.cv_ghost_cells, e}]);
			}
			std::printf("\n");
			for(std::size_t e = 0;e < eqs;e++)
			{
				std::printf("%.15lf \t", reconstruction_conserved_value[e]);
			}
			std::printf("\n");
		}
	}
	std::free(reconstruction_conserved_value);

	return 0;
}


int main(){
	test_array_t();
	test_reconstruction();
	return 0;
}