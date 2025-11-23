#ifndef BOUNDARY_CONDITIONS_H_INCLUDED
#define BOUNDARY_CONDITIONS_H_INCLUDED

#include <cmath>

int set_cv_boundary_conditions(Array_t &cv_data, const Parameters_t &params)
{
	nd_array_data_t nd_array{cv_data.get_ptr(), params.dims.cv_dims};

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
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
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
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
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

	if(bc_left == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.cv_ghost_cells;
				const std::size_t inner_cell_x = params.cv_ghost_cells;
				const std::size_t inner_cell_y = j + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_right == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = j + params.cv_ghost_cells;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.cv_ghost_cells - 1;
				const std::size_t inner_cell_y = j + params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_top == Boundary_condition_t::free_outflow){	
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j + params.cv_ghost_cells;
				const std::size_t inner_cell_y = params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_bot == Boundary_condition_t::free_outflow){	
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.cv_ghost_cells;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.cv_ghost_cells;
				const std::size_t inner_cell_x = j + params.cv_ghost_cells;
				const std::size_t inner_cell_y = params.inner_cells_amount.y + params.cv_ghost_cells - 1;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::free_outflow && bc_top == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = params.cv_ghost_cells;
				const std::size_t inner_cell_y = params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_left == Boundary_condition_t::free_outflow && bc_bot == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.cv_ghost_cells + params.inner_cells_amount.y;
				const std::size_t inner_cell_x = params.cv_ghost_cells;
				const std::size_t inner_cell_y = params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_right == Boundary_condition_t::free_outflow && bc_top == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = params.cv_ghost_cells + params.inner_cells_amount.x + i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.cv_ghost_cells - 1;
				const std::size_t inner_cell_y = params.cv_ghost_cells;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	if(bc_right == Boundary_condition_t::free_outflow && bc_bot == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.cv_ghost_cells; i++){
			for(std::size_t j = 0; j < params.cv_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.cv_ghost_cells + params.inner_cells_amount.x;
				const std::size_t ghost_cell_y = j + params.cv_ghost_cells + params.inner_cells_amount.y;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.cv_ghost_cells - 1;
				const std::size_t inner_cell_y = params.inner_cells_amount.y + params.cv_ghost_cells - 1;
				for(std::size_t k = 0; k < params.eqs;k++){
					nd_array[{ghost_cell_x, ghost_cell_y, k}] = nd_array[{inner_cell_x, inner_cell_y, k}];
				}
			}
		}
	}
	return 0;
}

int set_w_x_boundary_conditions(Array_t &w_x_data, const Parameters_t &params)
{	
	nd_array_data_t nd_array{w_x_data.get_ptr(), params.dims.w_x_dims};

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

int set_w_boundary_conditions(Array_t &w_data, const Parameters_t &params)
{	
	nd_array_data_t nd_array{w_data.get_ptr(), params.dims.w_dims};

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

	if(bc_left == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = params.interfaces_ghost_cells;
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
	if(bc_right == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.interfaces_ghost_cells - 1;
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
	if(bc_top == Boundary_condition_t::free_outflow){	
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_bot == Boundary_condition_t::free_outflow){	
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.inner_cells_amount.y + params.interfaces_ghost_cells - 1;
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
	if(bc_left == Boundary_condition_t::free_outflow && bc_top == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_left == Boundary_condition_t::free_outflow && bc_bot == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells + params.inner_cells_amount.y;
				const std::size_t inner_cell_x = params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_right == Boundary_condition_t::free_outflow && bc_top == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = params.interfaces_ghost_cells + params.inner_cells_amount.x + i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.interfaces_ghost_cells - 1;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_right == Boundary_condition_t::free_outflow && bc_bot == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.interfaces_ghost_cells + params.inner_cells_amount.x;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells + params.inner_cells_amount.y;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.interfaces_ghost_cells - 1;
				const std::size_t inner_cell_y = params.inner_cells_amount.y + params.interfaces_ghost_cells - 1;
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

int set_q_boundary_conditions(Array_t &q_data, const Parameters_t &params)
{	
	nd_array_data_t nd_array{q_data.get_ptr(), params.dims.q_dims};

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

	if(bc_left == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = params.interfaces_ghost_cells;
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
	if(bc_right == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				const std::size_t ghost_cell_x = i + params.inner_cells_amount.x + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.interfaces_ghost_cells - 1;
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
	if(bc_top == Boundary_condition_t::free_outflow){	
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_bot == Boundary_condition_t::free_outflow){	
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.x; j++){
				const std::size_t ghost_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t ghost_cell_y = i + params.inner_cells_amount.y + params.interfaces_ghost_cells;
				const std::size_t inner_cell_x = j + params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.inner_cells_amount.y + params.interfaces_ghost_cells - 1;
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
	if(bc_left == Boundary_condition_t::free_outflow && bc_top == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_left == Boundary_condition_t::free_outflow && bc_bot == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells + params.inner_cells_amount.y;
				const std::size_t inner_cell_x = params.interfaces_ghost_cells;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_right == Boundary_condition_t::free_outflow && bc_top == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = params.interfaces_ghost_cells + params.inner_cells_amount.x + i;
				const std::size_t ghost_cell_y = j;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.interfaces_ghost_cells - 1;
				const std::size_t inner_cell_y = params.interfaces_ghost_cells;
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
	if(bc_right == Boundary_condition_t::free_outflow && bc_bot == Boundary_condition_t::free_outflow){
		for(std::size_t i = 0; i < params.interfaces_ghost_cells; i++){
			for(std::size_t j = 0; j < params.interfaces_ghost_cells; j++){
				const std::size_t ghost_cell_x = i + params.interfaces_ghost_cells + params.inner_cells_amount.x;
				const std::size_t ghost_cell_y = j + params.interfaces_ghost_cells + params.inner_cells_amount.y;
				const std::size_t inner_cell_x = params.inner_cells_amount.x + params.interfaces_ghost_cells - 1;
				const std::size_t inner_cell_y = params.inner_cells_amount.y + params.interfaces_ghost_cells - 1;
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

#endif