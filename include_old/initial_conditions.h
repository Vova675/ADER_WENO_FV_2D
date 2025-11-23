#ifndef INITIAL_CONDITIONS_H_INCLUDED
#define INITIAL_CONDITIONS_H_INCLUDED

#include <cmath>



int set_cv_boundary_conditions(floating_point_t* restrict cv_data, const Param_storage_t &params)
{
	const std::size_t cv_dims[] = {
		params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
		params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
		params.eqs};
	nd_array_data_t nd_array{cv_data, cv_dims};

	if(bc_top == Boundary_condition_t::periodic){	
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j + params.cv_ghost_cells;
				const std::size_t inner_cell_y = i + params.inner_cells_amount.y;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.cv_ghost_cells;
				const std::size_t inner_cell_x = j + params.cv_ghost_cells;
				const std::size_t inner_cell_y = i + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::periodic){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.cv_ghost_cells;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = j + params.cv_ghost_cells;
				const std::size_t inner_cell_x = i + params.cv_ghost_cells;
				const std::size_t inner_cell_y = j + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::periodic && bc_top == Boundary_condition_t::periodic){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.inner_cells_amount.y;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = j + params.inner_cells_amount.y + params.cv_ghost_cells;
				const std::size_t inner_cell_x = i + params.cv_ghost_cells;
				const std::size_t inner_cell_y = j + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = i + params.cv_ghost_cells;
				const std::size_t inner_cell_y = j + params.inner_cells_amount.y;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.inner_cells_amount.y + params.cv_ghost_cells;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}

	return 0;
}

int set_w_x_boundary_conditions(floating_point_t* restrict w_x_data, const Param_storage_t &params)
{	
	const std::size_t w_x_dims[] = {
			params.inner_cells_amount.x,
			params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
			params.dofs,
			params.eqs};
	nd_array_data_t nd_array{w_x_data, w_x_dims};

	if(bc_top == Boundary_condition_t::periodic){	
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j;
				const std::size_t inner_cell_y = i + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t k = 0; k < params.eqs;k++){
						nd_array[{ghost_cell_x, ghost_cell_y, l, k}] = nd_array[{inner_cell_x, inner_cell_y, l, k}];
					}
				}
			}
		}

		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.cv_ghost_cells;
				const std::size_t inner_cell_x = j;
				const std::size_t inner_cell_y = i + params.cv_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t k = 0; k < params.eqs;k++){
						nd_array[{ghost_cell_x, ghost_cell_y, l, k}] = nd_array[{inner_cell_x, inner_cell_y, l, k}];
					}
				}
			}
		}
	}
	return 0;
}

int set_w_boundary_conditions(floating_point_t* restrict w_data, const Param_storage_t &params)
{	
	const std::size_t w_dims[] = {
			params.inner_cells_amount.x + 2 * params.interfaces_ghost_cells,
			params.inner_cells_amount.y + 2 * params.interfaces_ghost_cells,
			params.dofs,
			params.dofs,
			params.eqs};
	nd_array_data_t nd_array{w_data, w_dims};

	if(bc_top == Boundary_condition_t::periodic){	
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = i + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}

		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = i + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::periodic){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::periodic && bc_top == Boundary_condition_t::periodic){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = i + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = j + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t k = 0; k < params.eqs;k++){
							nd_array[{ghost_cell_x, ghost_cell_y, l, g, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, k}];
						}
					}
				}
			}
		}
	}
	return 0;
}

int set_q_boundary_conditions(floating_point_t* restrict q_data, const Param_storage_t &params)
{	
	const std::size_t q_dims[] = {
			params.inner_cells_amount.x + 2 * params.interfaces_ghost_cells,
			params.inner_cells_amount.y + 2 * params.interfaces_ghost_cells,
			params.dofs,
			params.dofs,
			params.dofs,
			params.eqs};
	nd_array_data_t nd_array{q_data, q_dims};

	if(bc_top == Boundary_condition_t::periodic){	
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = i + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}

		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = i + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::periodic){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::periodic && bc_top == Boundary_condition_t::periodic){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = i + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = j + params.inner_cells_amount.y;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = i + params.inner_cells_amount.x;
				const std::size_t inner_cell_y = j + params.interfaces_ghost_cells;
				for(std::size_t l = 0; l < params.dofs;l++){
					for(std::size_t g = 0; g < params.dofs;g++){
						for(std::size_t f = 0; f < params.dofs;f++){
							for(std::size_t k = 0; k < params.eqs;k++){
								nd_array[{ghost_cell_x, ghost_cell_y, l, g, f, k}] = nd_array[{inner_cell_x, inner_cell_y, l, g, f, k}];
							}
						}
					}
				}
			}
		}
	}
	return 0;
}

void set_cv_initial_conditions(floating_point_t* restrict cv_data, const Param_storage_t &params)
{
	const std::size_t cv_dims[] = {
		params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
		params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
		params.eqs};
	//std::printf("%zu\t%zu\t%zu\n", cv_dims[0], cv_dims[1], cv_dims[2]);
	nd_array_data_t cv_array{cv_data, cv_dims};

	#ifdef USE_IC_CONST
	for(std::size_t cell_num_x = 0;cell_num_x < params.inner_cells_amount.x;cell_num_x++){
		for(std::size_t cell_num_y = 0;cell_num_y < params.inner_cells_amount.y;cell_num_y++){
			const floating_point_t rho = 1.0 + cell_num_x + cell_num_y;
			const floating_point_t u_x = 0.0;
			const floating_point_t u_y = 0.0;
			const floating_point_t p = 1.0;
			const floating_point_t epsilon = p / (gamma_minus_one);
			for(std::size_t k1 = 0; k1 < params.dofs; k1++){
				for(std::size_t k2 = 0; k2 < params.dofs; k2++){
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 0}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 1}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * u_x * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 2}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * u_y * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 3}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * (epsilon + 0.5 * rho * (u_x * u_x + u_y * u_y));
				}
			}
		}
	}
	#endif

	#ifdef USE_IC_SIN
	static const floating_point_t a = 0.5;
	auto get_rho = [](const floating_point_t x, const floating_point_t y) -> floating_point_t { return 1.0 + a * std::sin(4 * pi * (x + y)); };
	//auto get_rho = [](const floating_point_t x, const floating_point_t y) -> floating_point_t { return 1.0 + a * std::sin(4 * pi * x); };
	//auto get_rho = [](const floating_point_t x, const floating_point_t y) -> floating_point_t { return 1.0 + a * std::sin(4 * pi * y); };
	for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
		for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y; cell_num_y++){
			const floating_point_t p = 1.0;
			const floating_point_t u_x = 1.0;
			const floating_point_t u_y = 1.0;
			for(std::size_t k1 = 0; k1 < params.dofs; k1++){
				for(std::size_t k2 = 0; k2 < params.dofs; k2++){
					const floating_point_t left_coord_cell_x = params.limits_x.first + cell_num_x * params.dx;
					const floating_point_t left_coord_cell_y = params.limits_y.first + cell_num_y * params.dy;
					const floating_point_t x = left_coord_cell_x + params.matrix.nodes_coords_data[k1] * params.dx;
					const floating_point_t y = left_coord_cell_y + params.matrix.nodes_coords_data[k2] * params.dy;
					const floating_point_t rho = get_rho(x, y);
					const floating_point_t epsilon = p / (gamma_minus_one);
					//std::printf("cell: %zu,%zu = %lf\n", cell_num_x, cell_num_y, rho);

					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 0}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 1}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * u_x * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 2}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * u_y * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 3}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * (epsilon + 0.5 * rho * (u_x * u_x + u_y * u_y));
				}
			}
		}
	}
	#endif

	#ifdef USE_IC_SOD
	for(std::size_t cell_num = 0;cell_num < inner_cells_amount;cell_num++)
	{
		for(std::size_t i = 0;i < dofs;i++)
		{
			const floating_point_t left_coord_cell = limits.first + cell_num * dx;
			const floating_point_t x = left_coord_cell + nodes_coords_data[i] * dx;
			const floating_point_t x_center = (limits.second - limits.first) / 2.0;

			const floating_point_t rho = (x < x_center) ? 1.0 : 0.125;
			const floating_point_t velosity = (x < x_center) ? 0.0 : 0.0;
			const floating_point_t p = (x < x_center) ? 1.0 : 0.1;

			const floating_point_t epsilon = p / (gamma_minus_one);

			cv_array[{cell_num + cv_ghost_cells, 0}] += weight_data[i] * rho;
			cv_array[{cell_num + cv_ghost_cells, 1}] += weight_data[i] * velosity * rho;
			cv_array[{cell_num + cv_ghost_cells, 2}] += weight_data[i] * (epsilon + 0.5 * velosity * velosity * rho);
		}
	}
	#endif

	#ifdef USE_IC_LAX
	for(std::size_t cell_num = 0;cell_num < inner_cells_amount;cell_num++)
	{
		for(std::size_t i = 0;i < dofs;i++)
		{
			const floating_point_t left_coord_cell = limits.first + cell_num * dx;
			const floating_point_t x = left_coord_cell + noodes_coords_data[i] * dx;
			const floating_point_t x_center = (limits.second - limits.first) / 2.0;

			const floating_point_t rho = (x < x_center) ? 0.445 : 0.5;
			const floating_point_t velosity = (x < x_center) ? 0.698 : 0.0;
			const floating_point_t p = (x < x_center) ? 3.528 : 0.571;

			const floating_point_t epsilon = p / (gamma_minus_one);

			cv_array[{cell_num + cv_ghost_cells, 0}] += weight_data[i] * rho;
			cv_array[{cell_num + cv_ghost_cells, 1}] += weight_data[i] * velosity * rho;
			cv_array[{cell_num + cv_ghost_cells, 2}] += weight_data[i] * (epsilon + 0.5 * velosity * velosity * rho);
		}
	}
	#endif

	#ifdef USE_IC_TSW
	for(std::size_t cell_num = 0;cell_num < inner_cells_amount;cell_num++)
	{
		for(std::size_t i = 0;i < dofs;i++)
		{
			const floating_point_t left_coord_cell = limits.first + cell_num * dx;
			const floating_point_t x = left_coord_cell + noodes_coords_data[i] * dx;
			const floating_point_t x_center = (limits.second - limits.first) / 2.0;

			const floating_point_t rho = (x < x_center) ? 1.0 : 1.0;
			const floating_point_t velosity = (x < x_center) ? 1.0 : -1.0;
			const floating_point_t p = (x < x_center) ? 1.0 : 1.0;

			const floating_point_t epsilon = p / (gamma_minus_one);

			cv_array[{cell_num + cv_ghost_cells, 0}] += weight_data[i] * rho;
			cv_array[{cell_num + cv_ghost_cells, 1}] += weight_data[i] * velosity * rho;
			cv_array[{cell_num + cv_ghost_cells, 2}] += weight_data[i] * (epsilon + 0.5 * velosity * velosity * rho);
		}
	}
	#endif

	#ifdef USE_IC_TRW
	for(std::size_t cell_num = 0;cell_num < inner_cells_amount;cell_num++)
	{
		for(std::size_t i = 0;i < dofs;i++)
		{
			const floating_point_t left_coord_cell = limits.first + cell_num * dx;
			const floating_point_t x = left_coord_cell + noodes_coords_data[i] * dx;
			const floating_point_t x_center = (limits.second - limits.first) / 2.0;

			const floating_point_t rho = (x < x_center) ? 1.0 : 1.0;
			const floating_point_t velosity = (x < x_center) ? -1.0 : 1.0;
			const floating_point_t p = (x < x_center) ? 1.0 : 1.0;

			const floating_point_t epsilon = p / (gamma_minus_one);

			cv_array[{cell_num + cv_ghost_cells, 0}] += weight_data[i] * rho;
			cv_array[{cell_num + cv_ghost_cells, 1}] += weight_data[i] * velosity * rho;
			cv_array[{cell_num + cv_ghost_cells, 2}] += weight_data[i] * (epsilon + 0.5 * velosity * velosity * rho);
		}
	}
	#endif
}

#endif