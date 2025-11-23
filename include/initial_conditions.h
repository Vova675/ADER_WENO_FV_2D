#ifndef INITIAL_CONDITIONS_H_INCLUDED
#define INITIAL_CONDITIONS_H_INCLUDED

#include <cmath>

#include "nd_array_data.h"

void set_cv_initial_conditions(Array_t &cv_data, const Parameters_t &params)
{
	//std::printf("%zu\t%zu\t%zu\n", cv_dims[0], cv_dims[1], cv_dims[2]);
	nd_array_data_t cv_array{cv_data.get_ptr(), params.dims.cv_dims};

	#ifdef USE_IC_VORTEX
	for(std::size_t cell_num_x = 0;cell_num_x < params.inner_cells_amount.x;cell_num_x++){
		for(std::size_t cell_num_y = 0;cell_num_y < params.inner_cells_amount.y;cell_num_y++){
			const floating_point_t s = 5.0;
        	const floating_point_t center = 5.0;

        	for(std::size_t k1 = 0; k1 < params.dofs; k1++){
				for(std::size_t k2 = 0; k2 < params.dofs; k2++){
		        	const floating_point_t left_coord_cell_x = params.limits_x.first + cell_num_x * params.dx;
					const floating_point_t left_coord_cell_y = params.limits_y.first + cell_num_y * params.dy;
		        	const floating_point_t x = left_coord_cell_x + params.matrix.nodes_coords_data[k1] * params.dx;
					const floating_point_t y = left_coord_cell_y + params.matrix.nodes_coords_data[k2] * params.dy;

		        	const floating_point_t r_sqr = std::pow((x - center),2) + std::pow((y - center),2);
			        const floating_point_t dT = -(s*s) * 0.4 * std::exp(1.0 - r_sqr) / (8.0 * 1.4 * pi * pi);
			        const floating_point_t drho = std::pow((1.0 + dT),1.0/0.4) - 1;
			        const floating_point_t dp = std::pow((1.0 + dT),1.4/0.4) - 1;
			        const floating_point_t du_x = -(y - center) * s * std::exp((1 - r_sqr)/2.0) / (2.0 * pi);
			        const floating_point_t du_y = (x - center) * s * std::exp((1 - r_sqr)/2.0) / (2.0 * pi);

			        const floating_point_t rho = 1.0 + drho;
			        const floating_point_t u_x = 1.0 + du_x;
					const floating_point_t u_y = 1.0 + du_y;
			        const floating_point_t p = 1.0 + dp;

			        const floating_point_t epsilon = p / (gamma_minus_one);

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

	#ifdef USE_IC_ZND
	const floating_point_t R = 0.3;
	const floating_point_t center = 0.0;

	for(std::size_t cell_num_x = 0;cell_num_x < params.inner_cells_amount.x;cell_num_x++){
		for(std::size_t cell_num_y = 0;cell_num_y < params.inner_cells_amount.y;cell_num_y++){
        	for(std::size_t k1 = 0; k1 < params.dofs; k1++){
				for(std::size_t k2 = 0; k2 < params.dofs; k2++){
		        	const floating_point_t left_coord_cell_x = params.limits_x.first + cell_num_x * params.dx;
					const floating_point_t left_coord_cell_y = params.limits_y.first + cell_num_y * params.dy;
		        	const floating_point_t x = left_coord_cell_x + params.matrix.nodes_coords_data[k1] * params.dx;
					const floating_point_t y = left_coord_cell_y + params.matrix.nodes_coords_data[k2] * params.dy;


					const floating_point_t r = std::sqrt((x - center) * (x - center) + (y - center) * (y - center));
					const floating_point_t gamma_x = (x - center) / r;
            		const floating_point_t gamma_y = (y - center) / r;
					const floating_point_t rho = (r < R) ? 1.4 : 0.887565;
					const floating_point_t u_x = (r < R) ? 0.577350 * gamma_x : 0.0;
					const floating_point_t u_y = (r < R) ? 0.577350 * gamma_y : 0.0;
					const floating_point_t p = (r < R) ? 1.0 : 0.191709;
					const floating_point_t c1 = (r < R) ? 1.0e-12 : 1.0;
					const floating_point_t c2 = (r < R) ? 1.0 : 1.0e-12;

			        const floating_point_t epsilon = p / (gamma_minus_one);

					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 0}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 1}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * u_x * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 2}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * u_y * rho;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 3}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * (epsilon + 0.5 * rho * (u_x * u_x + u_y * u_y));
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 4}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * rho * c1;
					cv_array[{cell_num_x + params.cv_ghost_cells, cell_num_y + params.cv_ghost_cells, 5}] += 
						params.matrix.weight_data[k1] * params.matrix.weight_data[k2] * rho * c2;
				}
			}
		}
	}
	#endif

	#ifdef USE_IC_CONST
	for(std::size_t cell_num_x = 0;cell_num_x < params.inner_cells_amount.x;cell_num_x++){
		for(std::size_t cell_num_y = 0;cell_num_y < params.inner_cells_amount.y;cell_num_y++){
			///const floating_point_t rho = 1.0 + cell_num_x + cell_num_y;
			const floating_point_t rho = 1.0 + cell_num_x;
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
	///auto get_rho = [](const floating_point_t x, const floating_point_t y) -> floating_point_t { return 1.0 + a * std::sin(4 * pi * x); };
	///auto get_rho = [](const floating_point_t x, const floating_point_t y) -> floating_point_t { return 1.0 + a * std::sin(4 * pi * y); };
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
					const floating_point_t R = 0.5;
					///const floating_point_t x_center = 0.5;
					///const floating_point_t y_center = 0.5;
					const floating_point_t x_center = 0.0;
					const floating_point_t y_center = 0.0;
					const floating_point_t r = std::sqrt(pow(x_center - x, 2) + pow(y_center - y, 2));
					///std::printf("%lf, %lf, %lf\n", x, y, r);
		            
					const floating_point_t rho = (r <= R) ? 1.0 : 0.125;
					const floating_point_t u_x = 0.0;
					const floating_point_t u_y = 0.0;
					const floating_point_t p = (r <= R) ? 1.0 : 0.1;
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