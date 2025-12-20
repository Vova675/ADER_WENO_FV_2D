#ifndef WENO_RECONSTRUCTION_H_INCLUDED
#define WENO_RECONSTRUCTION_H_INCLUDED

#include "array_t.h"
#include "nd_array_data.h"
#include "basic_func.h"
#include "boundary_conditions.h"

const int r = 8;
const floating_point_t epsilon = 1.0e-14;


class WENO_reconstruction_yx_t{
public:
	WENO_reconstruction_yx_t(){}

	void set_solution(
		Array_t &w_data, 
		const Array_t &cv_data, 
		const Parameters_t &params)
	{
		nd_array_data_t w_array{w_data.get_ptr(), params.dims.w_dims};

		for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
			for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y; cell_num_y++){
				set_solution_in_cell(
					w_array.get_subarray({cell_num_x + params.interfaces_ghost_cells, cell_num_y + params.interfaces_ghost_cells}).get_ptr(),
					cv_data.get_ptr(),
					params,
					epsilon,
					r,
					cell_num_x,
					cell_num_y);
			}
		}

		/*for(std::size_t i = 0; i < params.inner_cells_amount.x; i++){
			for(std::size_t j = 0; j < params.inner_cells_amount.y; j++){
				std::printf("%zu, %zu\n", i, j);
				for(std::size_t p1 = 0; p1 < params.dofs; p1++){
					for(std::size_t k = 0; k < params.eqs; k++){
						std::printf("%lf ", w_array[{params.interfaces_ghost_cells + i, params.interfaces_ghost_cells + j, p1, 0, k}]);
					}
					std::printf("\n");
				}
				std::printf("\n");
			}
			std::printf("\n");
		}
		exit(-1);*/
	}

	void set_solution_in_cell(
		floating_point_t* const restrict w_data, 
		const floating_point_t* const restrict cv_data, 
		const Parameters_t &params,
		const floating_point_t epsilon,
		const int r,
		const std::size_t cell_num_x,
		const std::size_t cell_num_y)
	{

		const std::size_t stencil_amount = params.shift.get_stencil_amount();

		const std::size_t w_y_dims[] = {2 * params.cv_ghost_cells + 1, params.dofs, params.eqs};
		Array_t w_y_data(get_disp(w_y_dims));
		nd_array_data_t w_y_array{w_y_data.get_ptr(), w_y_dims};

		for(std::size_t cell_w_y = 0; cell_w_y < 2 * params.dofs + 1; cell_w_y++){

			///std::printf("cell_x: %zu, cell_y: %zu, cell_inner: %zu\n", params.cv_ghost_cells + cell_num_x, params.cv_ghost_cells + cell_num_y, cell_w_x + cell_num_y);

			const std::size_t R_dims[] = {stencil_amount, params.dofs, params.dofs};
			const std::size_t cv_dims[] = {
			params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
			params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
			params.eqs};
			const std::size_t w_s_dims[] = {stencil_amount, params.dofs, params.eqs};
			nd_array_data_t R_array{params.matrix.R_data.get_ptr(), R_dims}; 
			nd_array_data_t cv_array{cv_data, cv_dims};
			Array_t w_s_data(get_disp(w_s_dims));
			nd_array_data_t w_s_array{w_s_data.get_ptr(), w_s_dims};
			///std::printf("%zu\n", cell_w_x + cell_num_y);

			///Без blas
			for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t p1 = 0; p1 < params.dofs; p1++){
					for(std::size_t k = 0; k < params.eqs; k++){
						for(std::size_t n = 0; n < params.dofs; n++){
							w_s_array[{stencil_num, p1, k}] += 
								R_array[{stencil_num, p1, n}] * 
								cv_array[{cell_w_y + cell_num_x, params.cv_ghost_cells + cell_num_y - params.shift.get_l(stencil_num) + n, k}];
						}
					}
				}
			}

			///Blas
			/*Mkl_jit_sample R_mult_u_kernel = params.WENO_kernels.R_mult_u_kernel;
			for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				R_mult_u_kernel.gemm(
					R_array.get_subarray({stencil_num}).get_ptr(),
					cv_array.get_subarray({cell_w_y + cell_num_x, params.cv_ghost_cells + cell_num_y - params.shift.get_l(stencil_num)}).get_ptr(),
					w_s_array.get_subarray({stencil_num}).get_ptr()
					);
			}*/
			
			const std::size_t Sigma_dims[] = {params.dofs, params.dofs};
			const std::size_t sigma_s_dims[] = {stencil_amount, params.eqs};
			Array_t sigma_s_data(get_disp(sigma_s_dims));
			nd_array_data_t Sigma_array{params.matrix.Sigma_data.get_ptr(), Sigma_dims};
			nd_array_data_t sigma_s_array{sigma_s_data.get_ptr(), sigma_s_dims};

			for(std::size_t  stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					for(std::size_t p1 = 0; p1 < params.dofs; p1++){
						for(std::size_t q1 = 0; q1 < params.dofs; q1++){
							sigma_s_array[{stencil_num, k}] += Sigma_array[{p1, q1}] * w_s_array[{stencil_num, p1, k}] * w_s_array[{stencil_num, q1, k}];
						}
					}
				}
			}

			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					std::printf("%lf ", sigma_s_array[{stencil_num, k}]);
				}
				std::printf("\n");
			}
			std::printf("\n");*/
			//exit(-1);

			const std::size_t omega_tilda_s_dims[] = {stencil_amount, params.eqs};
			Array_t omega_tilda_s_data(get_disp(omega_tilda_s_dims));
			nd_array_data_t omega_tilda_s_array{omega_tilda_s_data.get_ptr(), omega_tilda_s_dims};

			for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				const floating_point_t lambda_s = (params.shift.get_l(stencil_num) == 0 || params.shift.get_l(stencil_num) == params.degree) ? 1.0 : 1.0e+5;
				for(std::size_t k = 0;k < params.eqs;k++){
					omega_tilda_s_array[{stencil_num, k}] = lambda_s / std::pow(sigma_s_array[{stencil_num, k}] + epsilon, r);
				}
			}
			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					std::printf("%lf ", omega_tilda_s_array[{stencil_num, k}]);
				}
				std::printf("\n");
			}
			std::printf("\n");
			exit(-1);*/


			const std::size_t omega_s_dims[] = {stencil_amount, params.eqs};
			Array_t omega_s_data(get_disp(omega_s_dims));
			nd_array_data_t omega_s_array{omega_s_data.get_ptr(), omega_s_dims};

			for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				for(std::size_t k = 0;k < params.eqs;k++){
					floating_point_t omega_tilda_sum = 0.0;
					for(std::size_t i = 0;i < stencil_amount;i++){
						omega_tilda_sum += omega_tilda_s_array[{i, k}];
					}
					omega_s_array[{stencil_num, k}] = omega_tilda_s_array[{stencil_num, k}] / omega_tilda_sum;
				}
			}


			for(std::size_t k = 0; k < params.eqs; k++){
				for(std::size_t p1 = 0; p1 < params.dofs; p1++){
					for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
						w_y_array[{cell_w_y, p1, k}] += omega_s_array[{stencil_num, k}] * w_s_array[{stencil_num, p1, k}];
					}
				}
			}
		}

		const std::size_t w_s_dims[] = {stencil_amount, params.dofs, params.dofs, params.eqs};
		Array_t w_s_data(get_disp(w_s_dims));
		nd_array_data_t w_s_array{w_s_data.get_ptr(), w_s_dims};


		const std::size_t Sigma_dims[] = {params.dofs, params.dofs};
		nd_array_data_t Sigma_array{params.matrix.Sigma_data.get_ptr(), Sigma_dims};


		const std::size_t sigma_s_dims[] = {stencil_amount, params.eqs};
		Array_t sigma_s_data(get_disp(sigma_s_dims));
		nd_array_data_t sigma_s_array{sigma_s_data.get_ptr(), sigma_s_dims};


		const std::size_t omega_tilda_s_dims[] = {stencil_amount, params.eqs};
		Array_t omega_tilda_s_data(get_disp(omega_tilda_s_dims));
		nd_array_data_t omega_tilda_s_array{omega_tilda_s_data.get_ptr(), omega_tilda_s_dims};


		const std::size_t omega_s_dims[] = {stencil_amount, params.eqs};
		Array_t omega_s_data(get_disp(omega_s_dims));
		nd_array_data_t omega_s_array{omega_s_data.get_ptr(), omega_s_dims};


		const std::size_t w_dims[] = {params.dofs, params.dofs, params.eqs};
		nd_array_data_t w_array{w_data, w_dims};

		const std::size_t R_dims[] = {stencil_amount, params.dofs, params.dofs};
		nd_array_data_t R_array{params.matrix.R_data.get_ptr(), R_dims}; 

		/*for(std::size_t cell_w_y = 0; cell_w_y < 2 * params.dofs + 1; cell_w_y++){
			for(std::size_t p2 = 0; p2 < params.dofs; p2++){
				for(std::size_t k = 0; k < params.eqs; k++){
					std::printf("%lf ", w_y_array[{cell_w_y, p2, k}]);
				}
				std::printf("\n");
			}
			std::printf("\n");
		}
		exit(-1);*/

		for(std::size_t p1 = 0; p1 < params.dofs; p1++){
			///Без blas
			zeros(w_s_data.get_ptr(), get_disp(w_s_dims));
			for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						for(std::size_t n = 0; n < params.dofs; n++){
							///std::printf("%zu\n", params.cv_ghost_cells - params.shift.get_l(stencil_num) - 1);
							w_s_array[{stencil_num, p2, p1, k}] += 
								R_array[{stencil_num, p2, n}] * 
								w_y_array[{params.cv_ghost_cells - params.shift.get_l(stencil_num) + n, p1, k}];
						}
					}
				}
			}

			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						std::printf("%lf", w_s_array[{stencil_num, p2, p1, k}]);
					}
					std::printf("\n");
				}
				std::printf("\n");
			}
			std::printf("\n");
			std::printf("\n");*/

			
			///Blas
			/*Mkl_jit_sample R_mult_w_y_kernel{
				params.dofs, params.dofs * params.eqs, params.dofs, 
				params.dofs, params.dofs * params.eqs, params.dofs * params.eqs, 1.0, 0.0};
			zeros(w_s_data.get_ptr(), get_disp(w_s_dims));
			for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				R_mult_w_y_kernel.gemm(
					R_array.get_subarray({stencil_num}).get_ptr(),
					w_y_array.get_subarray({params.cv_ghost_cells - params.shift.get_l(stencil_num)}).get_ptr(),
					w_s_array.get_subarray({stencil_num}).get_ptr()
					);
			}*/

			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						std::printf("%lf", w_s_array[{stencil_num, p2, p1, k}]);
					}
					std::printf("\n");
				}
				std::printf("\n");
			}
			std::printf("\n");
			std::printf("\n");*/

			//exit(-1);

		///for(std::size_t p1 = 0; p1 < params.dofs; p1++){


			zeros(sigma_s_data.get_ptr(), get_disp(sigma_s_dims));
			for(std::size_t  stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					for(std::size_t p2 = 0; p2 < params.dofs; p2++){
						for(std::size_t q2 = 0; q2 < params.dofs; q2++){
							sigma_s_array[{stencil_num, k}] += Sigma_array[{p2, q2}] * w_s_array[{stencil_num, p2, p1, k}] * w_s_array[{stencil_num, q2, p1, k}];
						}
					}
				}
			}

			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					std::printf("%lf ", sigma_s_array[{stencil_num, k}]);
				}
				std::printf("\n");
			}
			std::printf("\n");*/

			zeros(omega_tilda_s_data.get_ptr(), get_disp(omega_tilda_s_dims));
			for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				const floating_point_t lambda_s = (params.shift.get_l(stencil_num) == 0 || params.shift.get_l(stencil_num) == params.degree) ? 1.0 : 1.0e+5;
				for(std::size_t k = 0;k < params.eqs;k++){
					omega_tilda_s_array[{stencil_num, k}] = lambda_s / std::pow(sigma_s_array[{stencil_num, k}] + epsilon, r);
				}
			}

			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					std::printf("%lf ", omega_tilda_s_array[{stencil_num, k}]);
				}
				std::printf("\n");
			}
			std::printf("\n");*/

			zeros(omega_s_data.get_ptr(), get_disp(omega_s_dims));
			for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				for(std::size_t k = 0;k < params.eqs;k++){
					floating_point_t omega_tilda_sum = 0.0;
					for(std::size_t i = 0;i < stencil_amount;i++){
						omega_tilda_sum += omega_tilda_s_array[{i, k}];
					}
					omega_s_array[{stencil_num, k}] = omega_tilda_s_array[{stencil_num, k}] / omega_tilda_sum;
				}
			}


			for(std::size_t k = 0; k < params.eqs; k++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
						w_array[{p2, p1, k}] += omega_s_array[{stencil_num, k}] * w_s_array[{stencil_num, p2, p1, k}];
					}
				}
			}
		}
		//exit(-1);
	}
};

class WENO_reconstruction_x_y_t{
public:
	WENO_reconstruction_x_y_t(){}

	void set_solution(
		Array_t &w_data, 
		const Array_t &cv_data, 
		const Parameters_t &params)
	{
		assert(w_data.get_ptr() != nullptr);
		assert(cv_data.get_ptr() != nullptr);
		nd_array_data_t w_array{w_data.get_ptr(), params.dims.w_dims};
		const std::size_t w_x_dims[] = {params.inner_cells_amount.x, 2 * params.cv_ghost_cells + params.inner_cells_amount.y, params.dofs, params.eqs};
		Array_t w_x_data(get_disp(w_x_dims));
		nd_array_data_t w_x_array{w_x_data.get_ptr(), w_x_dims};
		for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
			for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y + 2 * params.cv_ghost_cells; cell_num_y++){
				set_solution_x(
					w_x_array.get_ptr(),
					cv_data.get_ptr(),
					params,
					epsilon,
					r,
					cell_num_x,
					cell_num_y);
			}
		}

		for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
			for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y; cell_num_y++){
				set_solution_y(
					w_array.get_ptr(),
					w_x_array.get_ptr(),
					params,
					epsilon,
					r,
					cell_num_x,
					cell_num_y);
			}
		}
	}

	void set_solution_x(
		floating_point_t* const restrict w_x_data, 
		const floating_point_t* const restrict cv_data, 
		const Parameters_t &params,
		const floating_point_t epsilon,
		const int r,
		const std::size_t cell_num_x,
		const std::size_t cell_num_y)
	{
		const std::size_t stencil_amount = params.shift.get_stencil_amount();

		const std::size_t w_x_dims[] = {params.inner_cells_amount.x, 2 * params.cv_ghost_cells + params.inner_cells_amount.y, params.dofs, params.eqs};
		nd_array_data_t w_x_array{w_x_data, w_x_dims};

		const std::size_t R_dims[] = {stencil_amount, params.dofs, params.dofs};
		const std::size_t cv_dims[] = {
		params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
		params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
		params.eqs};
		const std::size_t w_s_dims[] = {stencil_amount, params.dofs, params.eqs};
		nd_array_data_t R_array{params.matrix.R_data.get_ptr(), R_dims}; 
		nd_array_data_t cv_array{cv_data, cv_dims};
		Array_t w_s_data(get_disp(w_s_dims));
		nd_array_data_t w_s_array{w_s_data.get_ptr(), w_s_dims};

		///Без Blas
		/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t k = 0; k < params.eqs; k++){
					for(std::size_t n = 0; n < params.dofs; n++){
						w_s_array[{stencil_num, p1, k}] += 
							R_array[{stencil_num, p1, n}] * 
							cv_array[{params.cv_ghost_cells + cell_num_x - params.shift.get_l(stencil_num) + n, cell_num_y, k}];
					}
				}
			}
		}*/

		///Blas
		for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
			params.WENO_kernels.R_mult_u_kernel.gemm(
				R_array.get_subarray({stencil_num}).get_ptr(),
				cv_array.get_subarray({params.cv_ghost_cells + cell_num_x - params.shift.get_l(stencil_num), cell_num_y }).get_ptr(),
				w_s_array.get_subarray({stencil_num}).get_ptr()
				);
		}

		const std::size_t Sigma_dims[] = {params.dofs, params.dofs};
		const std::size_t sigma_s_dims[] = {stencil_amount, params.eqs};
		Array_t sigma_s_data(get_disp(sigma_s_dims));
		nd_array_data_t Sigma_array{params.matrix.Sigma_data.get_ptr(), Sigma_dims};
		nd_array_data_t sigma_s_array{sigma_s_data.get_ptr(), sigma_s_dims};

		for(std::size_t  stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
			for(std::size_t k = 0; k < params.eqs; k++){
				for(std::size_t p1 = 0; p1 < params.dofs; p1++){
					for(std::size_t q1 = 0; q1 < params.dofs; q1++){
						sigma_s_array[{stencil_num, k}] += Sigma_array[{p1, q1}] * w_s_array[{stencil_num, p1, k}] * w_s_array[{stencil_num, q1, k}];
					}
				}
			}
		}

		const std::size_t omega_tilda_s_dims[] = {stencil_amount, params.eqs};
		Array_t omega_tilda_s_data(get_disp(omega_tilda_s_dims));
		nd_array_data_t omega_tilda_s_array{omega_tilda_s_data.get_ptr(), omega_tilda_s_dims};

		for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
			const floating_point_t lambda_s = (params.shift.get_l(stencil_num) == 0 || params.shift.get_l(stencil_num) == params.degree) ? 1.0 : 1.0e+5;
			for(std::size_t k = 0;k < params.eqs;k++){
				omega_tilda_s_array[{stencil_num, k}] = lambda_s / std::pow(sigma_s_array[{stencil_num, k}] + epsilon, r);
			}
		}
		const std::size_t omega_s_dims[] = {stencil_amount, params.eqs};
		Array_t omega_s_data(get_disp(omega_s_dims));
		nd_array_data_t omega_s_array{omega_s_data.get_ptr(), omega_s_dims};

		for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
			for(std::size_t k = 0;k < params.eqs;k++){
				floating_point_t omega_tilda_sum = 0.0;
				for(std::size_t i = 0;i < stencil_amount;i++){
					omega_tilda_sum += omega_tilda_s_array[{i, k}];
				}
				omega_s_array[{stencil_num, k}] = omega_tilda_s_array[{stencil_num, k}] / omega_tilda_sum;
			}
		}

		for(std::size_t k = 0; k < params.eqs; k++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
					w_x_array[{cell_num_x, cell_num_y, p1, k}] += omega_s_array[{stencil_num, k}] * w_s_array[{stencil_num, p1, k}];
				}
			}
		}
	}

	void set_solution_y(
		floating_point_t* const restrict w_data, 
		const floating_point_t* const restrict w_x_data, 
		const Parameters_t &params,
		const floating_point_t epsilon,
		const int r,
		const std::size_t cell_num_x,
		const std::size_t cell_num_y)
	{
		const std::size_t stencil_amount = params.shift.get_stencil_amount();

		const std::size_t w_s_dims[] = {stencil_amount, params.dofs, params.dofs, params.eqs};
		Array_t w_s_data(get_disp(w_s_dims));
		nd_array_data_t w_s_array{w_s_data.get_ptr(), w_s_dims};

		const std::size_t w_x_dims[] = {params.inner_cells_amount.x, 2 * params.cv_ghost_cells + params.inner_cells_amount.y, params.dofs, params.eqs};
		nd_array_data_t w_x_array{w_x_data, w_x_dims};

		const std::size_t Sigma_dims[] = {params.dofs, params.dofs};
		nd_array_data_t Sigma_array{params.matrix.Sigma_data.get_ptr(), Sigma_dims};


		const std::size_t sigma_s_dims[] = {stencil_amount, params.eqs};
		Array_t sigma_s_data(get_disp(sigma_s_dims));
		nd_array_data_t sigma_s_array{sigma_s_data.get_ptr(), sigma_s_dims};


		const std::size_t omega_tilda_s_dims[] = {stencil_amount, params.eqs};
		Array_t omega_tilda_s_data(get_disp(omega_tilda_s_dims));
		nd_array_data_t omega_tilda_s_array{omega_tilda_s_data.get_ptr(), omega_tilda_s_dims};


		const std::size_t omega_s_dims[] = {stencil_amount, params.eqs};
		Array_t omega_s_data(get_disp(omega_s_dims));
		nd_array_data_t omega_s_array{omega_s_data.get_ptr(), omega_s_dims};

		nd_array_data_t w_array{w_data, params.dims.w_dims};

		const std::size_t R_dims[] = {stencil_amount, params.dofs, params.dofs};
		nd_array_data_t R_array{params.matrix.R_data.get_ptr(), R_dims};
		
		///Blas
		for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				params.WENO_kernels.R_mult_w_x_kernel.gemm(
					R_array.get_subarray({stencil_num}).get_ptr(),
					w_x_array.get_subarray({cell_num_x, cell_num_y + params.cv_ghost_cells - params.shift.get_l(stencil_num), p1}).get_ptr(),
					w_s_array.get_subarray({stencil_num, p1}).get_ptr()
					);
			}
		}

		for(std::size_t p1 = 0; p1 < params.dofs; p1++){
			///Без Blas
			/*for(std::size_t stencil_num = 0;stencil_num < stencil_amount;stencil_num++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						for(std::size_t n = 0; n < params.dofs; n++){
							w_s_array[{stencil_num, p1, p2, k}] += 
								R_array[{stencil_num, p2, n}] * 
								w_x_array[{cell_num_x, cell_num_y + params.cv_ghost_cells - params.shift.get_l(stencil_num) + n, p1, k}];
						}
					}
				}
			}*/

		//for(std::size_t p1 = 0; p1 < params.dofs; p1++){
			
			for(std::size_t  stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				for(std::size_t k = 0; k < params.eqs; k++){
					for(std::size_t p2 = 0; p2 < params.dofs; p2++){
						for(std::size_t q2 = 0; q2 < params.dofs; q2++){
							sigma_s_array[{stencil_num, k}] += Sigma_array[{p2, q2}] * w_s_array[{stencil_num, p1, p2, k}] * w_s_array[{stencil_num, p1, q2, k}];
						}
					}
				}
			}

			for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				const floating_point_t lambda_s = (params.shift.get_l(stencil_num) == 0 || params.shift.get_l(stencil_num) == params.degree) ? 1.0 : 1.0e+5;
				for(std::size_t k = 0;k < params.eqs;k++){
					omega_tilda_s_array[{stencil_num, k}] = lambda_s / std::pow(sigma_s_array[{stencil_num, k}] + epsilon, r);
				}
			}

			for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
				for(std::size_t k = 0;k < params.eqs;k++){
					floating_point_t omega_tilda_sum = 0.0;
					for(std::size_t i = 0;i < stencil_amount;i++){
						omega_tilda_sum += omega_tilda_s_array[{i, k}];
					}
					omega_s_array[{stencil_num, k}] = omega_tilda_s_array[{stencil_num, k}] / omega_tilda_sum;
				}
			}

			for(std::size_t k = 0; k < params.eqs; k++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t stencil_num = 0; stencil_num < stencil_amount; stencil_num++){
						w_array[{cell_num_x + params.interfaces_ghost_cells, cell_num_y + params.interfaces_ghost_cells, p1, p2, k}] += omega_s_array[{stencil_num, k}] * w_s_array[{stencil_num, p1, p2, k}];
					}
				}
			}
		}
	}	
};

#endif