#ifndef LST_DG_PREDICTOR_H_INCLUDED
#define LST_DG_PREDICTOR_H_INCLUDED

#include <cmath>
#include <stdexcept>
#include <algorithm>

#include "shift.h"
#include "mkl_jit_sample.h"


constexpr std::size_t iter_max = 1'00;
constexpr floating_point_t predictor_error = std::is_same_v<floating_point_t, double> ? 1.0e-12 : 1.0e-5;

class LST_DG_predictor_t
{
public:

	LST_DG_predictor_t(){}

	~LST_DG_predictor_t() noexcept{}

	void set_solution(
		Array_t &q_data, 
		const Array_t &w_data,
		const floating_point_t dt, 
		const Parameters_t &params)
	{
		nd_array_data_t q_array{q_data.get_ptr(), params.dims.q_dims};
		nd_array_data_t w_array{w_data.get_ptr(), params.dims.w_dims};
		
		for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
			for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y; cell_num_y++){
				///std::printf("%zu, %zu\n", cell_num_x, cell_num_y);
				set_solution_in_cell(
					q_array.get_subarray({params.interfaces_ghost_cells + cell_num_x, params.interfaces_ghost_cells + cell_num_y}).get_ptr(),
					w_array.get_subarray({params.interfaces_ghost_cells + cell_num_x, params.interfaces_ghost_cells + cell_num_y}).get_ptr(),
					dt,
					params);
			}
		}
	}

	void set_solution_in_cell(
		floating_point_t* const restrict q_data, 
		const floating_point_t* const restrict w_data, 
		const floating_point_t dt, 
		const Parameters_t &params)
	{
		bool solution_is_obtained = false;

		const std::size_t q_init_dims[] = {
			params.dofs, 
			params.dofs, 
			params.dofs,
			params.eqs};
		const std::size_t w_dims[] = {
			params.dofs,
			params.dofs,
			params.eqs};
		Array_t q_init(get_disp(q_init_dims));
		nd_array_data_t q_init_array(q_init.get_ptr(), q_init_dims);
		nd_array_data_t w_array(w_data, w_dims);

		for(std::size_t p0 = 0; p0 < params.dofs; p0++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						q_init_array[{p0, p1, p2, k}] = w_array[{p1, p2, k}];
					}
				}
			}
		}

		const std::size_t q_prev_dims[] = {
			params.dofs, 
			params.dofs,
			params.dofs,
			params.eqs};
		Array_t q_prev(get_disp(q_prev_dims));
		nd_array_data_t q_prev_array(q_prev.get_ptr(), q_prev_dims);
		for(std::size_t p0 = 0; p0 < params.dofs; p0++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						q_prev_array[{p0, p1, p2, k}] = q_init_array[{p0, p1, p2, k}];
					}
				}
			}
		}

		const std::size_t q_next_dims[] = {
			params.dofs, 
			params.dofs,
			params.dofs,
			params.eqs};
		Array_t q_next(get_disp(q_next_dims));
		nd_array_data_t q_next_array(q_next.get_ptr(), q_next_dims);

		for (std::size_t iter_number = 0; iter_number < iter_max; iter_number++){
			one_iter_solution(q_next, q_prev, solution_is_obtained, q_init, dt, params);

			if(solution_is_obtained){
				break;
			}
			else{
				zeros(q_next.get_ptr(), get_disp(q_next_dims));
			}
		}

		if (solution_is_obtained) {
			using std::copy_n;
			copy_n(q_next.get_ptr(), params.dofs * params.dofs * params.dofs * params.eqs, q_data);
		} else {
			const floating_point_t this_is_nan = 
				#ifdef USE_DOUBLE
				0.0/0.0
				#endif
				#ifdef USE_FLOAT
				0.0f/0.0f
				#endif
			;
			//assert(std::isnan(this_is_nan));
			using std::copy_n;
			for (std::size_t i = 0; i < params.dofs * params.dofs * params.dofs * params.eqs; ++i) {
				q_data[i] = this_is_nan;
			}
		}

		if (!solution_is_obtained) {
			throw std::runtime_error{"LST solution is not obtained!"};
		}
	}

	void one_iter_solution(
		Array_t &q_next,
	    Array_t &q_prev, 
	    bool &solution_is_obtained,
		const Array_t &q_init,  
		const floating_point_t dt, 
		const Parameters_t& params)
	{
		Array_t f_xi_hat(get_disp(params.dims.f_hat_dims));
		Array_t f_eta_hat(get_disp(params.dims.f_hat_dims));
		Array_t s_hat(get_disp(params.dims.s_hat_dims));
		Array_t kappa_mu_f_xi(get_disp(params.dims.kappa_mu_f_xi_dims));
		Array_t kappa_mu_f_eta(get_disp(params.dims.kappa_mu_f_eta_dims));
		Array_t mu_mult_s(get_disp(params.dims.mu_mult_s_dims));

		nd_array_data_t f_xi_hat_array(f_xi_hat.get_ptr(), params.dims.f_hat_dims);
		nd_array_data_t f_eta_hat_array(f_eta_hat.get_ptr(), params.dims.f_hat_dims);
		nd_array_data_t s_hat_array(s_hat.get_ptr(), params.dims.s_hat_dims);

		nd_array_data_t kappa_mu_f_xi_array(kappa_mu_f_xi.get_ptr(), params.dims.kappa_mu_f_xi_dims);
		nd_array_data_t kappa_mu_f_eta_array(kappa_mu_f_eta.get_ptr(), params.dims.kappa_mu_f_eta_dims);
		nd_array_data_t mu_mult_s_array(mu_mult_s.get_ptr(), params.dims.mu_mult_s_dims);

		nd_array_data_t q_init_array(q_init.get_ptr(), params.dims.q_init_dims);
		nd_array_data_t q_prev_array(q_prev.get_ptr(), params.dims.q_prev_dims);
		nd_array_data_t q_next_array(q_next.get_ptr(), params.dims.q_next_dims);

		nd_array_data_t mu_tilda_array(params.matrix.mu_tilda_data.get_ptr(), params.dims.mu_tilda_dims);
		nd_array_data_t kappa_tilda_array(params.matrix.kappa_tilda_data.get_ptr(), params.dims.kappa_tilda_dims);

		const floating_point_t dt_div_dx = dt / params.dx;
		const floating_point_t dt_div_dy = dt / params.dy;
		floating_point_t global_error = 0.0;

		for (std::size_t p0 = 0; p0 < params.dofs; p0++){
			for (std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					set_rescaled_flux_terms_xi(
						f_xi_hat_array.get_subarray({p0, p1, p2}).get_ptr(), 
						q_prev_array.get_subarray({p0, p1, p2}).get_ptr(), 
						dt_div_dx, 
						params.eqs);
					set_rescaled_flux_terms_eta(
						f_eta_hat_array.get_subarray({p0, p1, p2}).get_ptr(), 
						q_prev_array.get_subarray({p0, p1, p2}).get_ptr(), 
						dt_div_dy, 
						params.eqs);
					set_rescaled_source_terms(
						s_hat_array.get_subarray({p0, p1, p2}).get_ptr(), 
						q_prev_array.get_subarray({p0, p1, p2}).get_ptr(), 
						dt, 
						params.eqs);
				}
			}
		}

		///Без blas
		/*for (std::size_t q0 = 0; q0 < params.dofs; ++q0) {
            for (std::size_t p2 = 0; p2 < params.dofs; ++p2) {
            	for(std::size_t k = 0; k < params.eqs; k++){
	            	for(std::size_t p1 = 0; p1 < params.dofs; p1++){
	            		for(std::size_t q1 = 0; q1 < params.dofs; q1++){
            				kappa_mu_f_xi_array[{q0, p1, p2, k}] += kappa_tilda_array[{p1, q1}] *  f_xi_hat_array[{q0, q1, p2, k}];
            			}
            		}
            	}
            }
        }*/

        ///Blas
        for (std::size_t q0 = 0; q0 < params.dofs; ++q0) {
		    for (std::size_t p2 = 0; p2 < params.dofs; ++p2) {
		        params.LST_kernels.kappa_mult_f_xi_kernel.gemm(
					kappa_tilda_array.get_ptr(),
					f_xi_hat_array.get_subarray({q0, 0, p2}).get_ptr(),
					kappa_mu_f_xi_array.get_subarray({q0, 0, p2}).get_ptr()
		        	);
		    }
		}

        ///Без blas
        /*for (std::size_t q0 = 0; q0 < params.dofs; ++q0) {
            for (std::size_t p1 = 0; p1 < params.dofs; ++p1) {
            	for(std::size_t k = 0; k < params.eqs; k++){
	            	for(std::size_t p2 = 0; p2 < params.dofs; p2++){
	            		for(std::size_t q2 = 0; q2 < params.dofs; q2++){
            				kappa_mu_f_eta_array[{q0, p1, p2, k}] += kappa_tilda_array[{p2, q2}] *  f_eta_hat_array[{q0, p1, q2, k}];
            			}
            		}
            	}
            }
        }*/

        ///Blas
        for (std::size_t q0 = 0; q0 < params.dofs; ++q0) {
		    for (std::size_t p1 = 0; p1 < params.dofs; ++p1) {
		        params.LST_kernels.kappa_mult_f_eta_kernel.gemm(
					kappa_tilda_array.get_ptr(),
					f_eta_hat_array.get_subarray({q0, p1, 0}).get_ptr(),
					kappa_mu_f_eta_array.get_subarray({q0, p1, 0}).get_ptr()
		        	);
		    }
		}

		for(std::size_t p0 = 0; p0 < params.dofs; p0++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						mu_mult_s_array[{p0, p1, p2, k}] = s_hat_array[{p0, p1, p2, k}] - (kappa_mu_f_eta_array[{p0, p1, p2, k}] + kappa_mu_f_xi_array[{p0, p1, p2, k}]);
					}
				}
			}
		}

		const std::size_t mu_mult_s_sum_f_dims[] = {
			params.dofs, 
			params.dofs,
			params.dofs,
			params.eqs};
		Array_t mu_mult_s_sum_f(get_disp(mu_mult_s_sum_f_dims));
		nd_array_data_t mu_mult_s_sum_f_array(mu_mult_s_sum_f.get_ptr(), mu_mult_s_sum_f_dims);

		///Без blas
		for (std::size_t p1 = 0; p1 < params.dofs; ++p1) {
            for(std::size_t p2 = 0; p2 < params.dofs; p2++){
            	for(std::size_t k = 0; k < params.eqs; k++){
	            	for(std::size_t q0 = 0; q0 < params.dofs; q0++){
	            		for(std::size_t p0 = 0; p0 < params.dofs; p0++){
            				mu_mult_s_sum_f_array[{p0, p1, p2, k}] += mu_tilda_array[{p0, q0}] *  mu_mult_s_array[{q0, p1, p2, k}];
            			}
            		}
            	}
            }
        }

        ///Blas (долго)
        /*for (std::size_t p1 = 0; p1 < params.dofs; ++p1) {
		    for (std::size_t p2 = 0; p2 < params.dofs; ++p2) {
		        params.LST_kernels.mu_mult_s_kernel.gemm(
		        	mu_tilda_array.get_ptr(),
		        	mu_mult_s_array.get_subarray({0, p1, p2}).get_ptr(),
		        	mu_mult_s_sum_f_array.get_subarray({0, p1, p2}).get_ptr()
		        	);
		    }
		}*/


        for(std::size_t p0 = 0; p0 < params.dofs; p0++){
			for(std::size_t p1 = 0; p1 < params.dofs; p1++){
				for(std::size_t p2 = 0; p2 < params.dofs; p2++){
					for(std::size_t k = 0; k < params.eqs; k++){
						q_next_array[{p0, p1, p2, k}] = q_init_array[{p0, p1, p2, k}] + mu_mult_s_sum_f_array[{p0, p1, p2, k}];
					}
				}
			}
		}

		const std::size_t elems_amount = params.dofs * params.dofs * params.dofs * params.eqs;
		for (std::size_t i = 0; i < elems_amount; ++i) {
			using std::abs;
			using std::max;
			const floating_point_t local_error = abs(q_prev[i] - q_next[i]);
			//std::printf("global_error: %.15lf\t%.15lf\n", local_error, global_error);
			//getchar();
			global_error = max(local_error, global_error);
		}
		
		if (global_error <= predictor_error) {
			solution_is_obtained = true;
		}

		std::copy_n(q_next.get_ptr(), elems_amount, q_prev.get_ptr());
	}
};

#endif // LST_DG_PREDICTOR_H_INCLUDED
