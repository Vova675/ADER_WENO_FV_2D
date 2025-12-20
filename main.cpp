#include <iostream>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <string>
#include <chrono>

///using floating_point_t = double;
#include "config.h"
#include "constants.h"
#include "basic_func.h"
#include "array_t.h"
#include "nd_array_data.h"
#include "flow_variables.h"
#include "initial_conditions.h"
#include "boundary_conditions.h"
#include "weno_reconstruction.h"
#include "lst_dg_predictor.h"
#include "ader_fv_scheme.h"

int update(
	Array_t& cv_prev, 
	const Array_t& cv_next, 
	const Parameters_t& params)
{
	const std::size_t cv_dims[] = {
		params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
		params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
		params.eqs};
	for(std::size_t i = 0; i < get_disp(cv_dims); i++){
		cv_prev[i] = cv_next[i];
	}

	return 0;
}

int print_in_file(
	const char* work_dir,
	const Array_t &cv_data, 
	const Parameters_t &parameters,
	const floating_point_t t)
{
	char file_name[256];
	//std::sprintf(file_name, "result/%s/WENO_degree_%zu/cells_%zu_%zu/data[t = %lf].dat", 
		//test_name, degree, inner_cells_amount_x, inner_cells_amount_y, t);
	std::sprintf(file_name, "%s/data[t = %lf].dat", work_dir, t);
	//std::printf("%s\n", file_name);
	FILE* file = fopen(file_name, "w");
	assert(file != nullptr);

	nd_array_data_t cv_nd_array{cv_data.get_ptr(), parameters.dims.cv_dims};

	for(std::size_t i = 0; i < parameters.inner_cells_amount.x; i++)
	{	
		for(std::size_t j = 0; j < parameters.inner_cells_amount.y; j++)
		{
			const floating_point_t x = (floating_point_t(i) + 0.5) * parameters.dx + parameters.limits_x.first;
			const floating_point_t y = (floating_point_t(j) + 0.5) * parameters.dy + parameters.limits_y.first;
			const Primitive_variables_t output_data = get_primitive_variables(
				cv_nd_array.get_subarray({i + parameters.cv_ghost_cells, j + parameters.cv_ghost_cells}).get_ptr());
			std::fprintf(file, "%.15lf\t%.15lf\t%.15lf\t%.15lf\t%.15lf\t%.15lf\t%.15lf\n", 
				x, y, output_data.rho, output_data.u_x, output_data.u_y, output_data.p, output_data.eps);
		}
	}

	fclose(file);
	return 0;
}

char* make_dir(const Parameters_t &parameters){
	char file_name[256];
	std::sprintf(file_name, "mkdir -p result/%s", test_name);
	std::system(file_name);
	std::sprintf(file_name, "mkdir -p result/%s/WENO_degree_%zu", test_name, parameters.degree);
	std::system(file_name);
	std::sprintf(file_name, "rm -r result/%s/WENO_degree_%zu/cells_%zu_%zu", test_name, parameters.degree, parameters.inner_cells_amount.x, parameters.inner_cells_amount.y);
	std::system(file_name);
	std::sprintf(file_name, "mkdir result/%s/WENO_degree_%zu/cells_%zu_%zu", test_name, parameters.degree, parameters.inner_cells_amount.x, parameters.inner_cells_amount.y);
	std::system(file_name);
	char* work_dir = static_cast<char*>(std::malloc(256 * sizeof(char)));
	std::sprintf(work_dir, "result/%s/WENO_degree_%zu/cells_%zu_%zu", test_name, parameters.degree, parameters.inner_cells_amount.x, parameters.inner_cells_amount.y);
	return work_dir;
}

Parameters_t set_parameters(const std::size_t degree, const std::size_t inner_cells_amount){
	//constexpr std::size_t degree = 2;
	//constexpr std::size_t dofs = get_dofs(degree);
	const std::size_t eqs = 4;	
  const std::size_t dofs = get_dofs(degree);

	const Cells_amount_t inner_cells(inner_cells_amount, inner_cells_amount);
	const Cells_amount_t interfaces_cells(inner_cells.x + 1, inner_cells.y + 1);
 
  const std::size_t cv_ghost_cells = dofs;	///dofs
	const std::size_t interfaces_ghost_cells = 1;

	//constexpr std::size_t cv_ghost_cells = dofs;	///dofs
	//constexpr std::size_t interfaces_ghost_cells = 1;
	
	constexpr std::pair<floating_point_t, floating_point_t> limits_x = {0.0, 1.0};
	constexpr std::pair<floating_point_t, floating_point_t> limits_y = {0.0, 1.0};
	//constexpr std::pair<floating_point_t, floating_point_t> limits_x = {-1.0, 1.0};
	//constexpr std::pair<floating_point_t, floating_point_t> limits_y = {-1.0, 1.0};

	const floating_point_t dx = (limits_x.second - limits_x.first) / inner_cells.x;
	const floating_point_t dy = (limits_y.second - limits_y.first) / inner_cells.y;

	const Parameters_t parameters(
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
	return parameters;
}
/*
void print_rec(const Array_t &cv_data, const Array_t &w_data, const Parameters_t &parameters){

	nd_array_data_t cv_nd_array{cv_data.get_ptr(), parameters.dims.cv_dims};
	nd_array_data_t w_nd_array{w_data.get_ptr(), parameters.dims.w_dims};

	floating_point_t* reconstruction_conserved_value = 
		static_cast<floating_point_t*>(std::malloc(parameters.eqs * sizeof(floating_point_t)));
	for(std::size_t i = 0; i < parameters.inner_cells_amount.x; i++){
		for(std::size_t j = 0; j < parameters.inner_cells_amount.y; j++){
			///std::printf("cell_num: %d, %d \n", i, j);
			for(std::size_t k = 0; k < parameters.eqs; k++){
				reconstruction_conserved_value[k] = 0.0;
				for(std::size_t l = 0;l < parameters.dofs;l++){	
					for(std::size_t m = 0;m < parameters.dofs;m++){
						reconstruction_conserved_value[k] += 
							parameters.matrix.weight_data[l] * 
							parameters.matrix.weight_data[m] * 
							w_nd_array[{i + parameters.interfaces_ghost_cells, j + parameters.interfaces_ghost_cells, l, m, k}];
					}
				}
			}
			std::printf("%zu, %zu\n", i, j);
			for(std::size_t e = 0;e < parameters.eqs;e++){
				std::printf("%.15lf\t", cv_nd_array[{i + parameters.cv_ghost_cells, j + parameters.cv_ghost_cells, e}]);
			}
			std::printf("\n");
			for(std::size_t e = 0;e < parameters.eqs;e++){
			std::printf("%.15lf\t", reconstruction_conserved_value[e]);
			}
			std::printf("\n");
		}
		std::printf("\n");
	}
	std::printf("\n");
	std::free(reconstruction_conserved_value);
}

void print_q(const Array_t &q_data, const Parameters_t &parameters){
	nd_array_data_t q_nd_array(q_data.get_ptr(), parameters.dims.q_dims);
	for(std::size_t i = 0; i < parameters.inner_cells_amount.x; i++){
		for(std::size_t j = 0; j < parameters.inner_cells_amount.y ; j++){
			std::printf("%zu, %zu\n", i, j);
			for(std::size_t k1 = 0; k1 < parameters.dofs; k1++){
				for(std::size_t k2 = 0; k2 < parameters.dofs; k2++){
					for(std::size_t k3 = 0; k3 < parameters.dofs; k3++){
						for(std::size_t k = 0;k < parameters.eqs; k++){
							std::printf("%lf\t", q_nd_array[{i + parameters.interfaces_ghost_cells, j + parameters.interfaces_ghost_cells, k1, k2, k3, k}]);
						}
						std::printf("\n");
					}
					std::printf("\n");
				}
				std::printf("\n");
			}
			std::printf("\n");
		}
		std::printf("\n");
	}
	std::printf("\n");
}

void print_w(const Array_t &w_data, const Parameters_t &parameters){
	nd_array_data_t w_nd_array(w_data.get_ptr(), parameters.dims.w_dims);
	for(std::size_t i = 0; i < parameters.inner_cells_amount.x; i++){
		for(std::size_t j = 0; j < parameters.inner_cells_amount.y ; j++){
			std::printf("%zu, %zu\n", i, j);
			for(std::size_t k1 = 0; k1 < parameters.dofs; k1++){
				for(std::size_t k2 = 0; k2 < parameters.dofs; k2++){
					for(std::size_t k = 0;k < parameters.eqs; k++){
						std::printf("%lf\t", w_nd_array[{i + parameters.interfaces_ghost_cells, j + parameters.interfaces_ghost_cells, k1, k2, k}]);
					}
					std::printf("\n");
				}
				std::printf("\n");
			}
			std::printf("\n");
		}
		std::printf("\n");
	}
	std::printf("\n");
}

void print_cv(const Array_t &cv_data, const Parameters_t &parameters){
	nd_array_data_t cv_nd_array(cv_data.get_ptr(), parameters.dims.cv_dims);
	for(std::size_t i = 0; i < parameters.inner_cells_amount.x; i++){
		for(std::size_t j = 0; j < parameters.inner_cells_amount.y ; j++){
			std::printf("%zu, %zu\n", i, j);
			for(std::size_t k = 0;k < parameters.eqs; k++){
				std::printf("%lf\t", cv_nd_array[{i + parameters.cv_ghost_cells, j + parameters.cv_ghost_cells, k}]);
			}
			std::printf("\n");
		}
		std::printf("\n");
	}
	std::printf("\n");
}
*/
int main(int argc, char** argv){
    
	const auto start{std::chrono::steady_clock::now()};
	const Parameters_t parameters = set_parameters(std::strtoull(argv[1], nullptr, 10), std::strtoull(argv[2], nullptr, 10));
	const char* work_dir = make_dir(parameters);

	///------------------Инициализация---------------------

	///WENO_reconstruction_t reconstruction{};
	WENO_reconstruction_x_y_t reconstruction{};
	LST_DG_predictor_t predictor{};
	ADER_WENO_FV_integrator_t ader_scheme{};

	Array_t cv_data(get_disp(parameters.dims.cv_dims));
	//Array_t cv_next_data(get_disp(parameters.dims.cv_dims));
	//nd_array_data_t cv_nd_array(cv_data.get_ptr(), parameters.dims.cv_dims);

	floating_point_t t = 0.0;
	floating_point_t dt = 0.0;

	set_cv_initial_conditions(cv_data, parameters);
	//print_in_file(work_dir, cv_data, parameters, t);

	Array_t w_data(get_disp(parameters.dims.w_dims));
	Array_t q_data(get_disp(parameters.dims.q_dims));
	Array_t cv_next_data(get_disp(parameters.dims.cv_dims));
	nd_array_data_t cv_nd_array(cv_data.get_ptr(), parameters.dims.cv_dims);
	nd_array_data_t q_nd_array(q_data.get_ptr(), parameters.dims.q_dims);
	nd_array_data_t w_nd_array(w_data.get_ptr(), parameters.dims.w_dims);
	
	bool is_final_time_step = false;
	while(t <= t_end && !is_final_time_step){
		zeros(w_data.get_ptr(), get_disp(parameters.dims.w_dims));
		zeros(q_data.get_ptr(), get_disp(parameters.dims.q_dims));
		
		dt = get_time_step(cv_data, parameters);
		if (t + dt >= t_end) {
            dt = t_end - t;
            is_final_time_step = true;
        }
		set_cv_boundary_conditions(cv_data, parameters);
		reconstruction.set_solution(w_data, cv_data, parameters);
		set_w_boundary_conditions(w_data, parameters);
		predictor.set_solution(q_data, w_data, dt, parameters);
		set_q_boundary_conditions(q_data, parameters);

		floating_point_t dt_div_dx = dt / parameters.dx;///delete
		floating_point_t dt_div_dy = dt / parameters.dy;

		ader_scheme.set_solution(
				cv_next_data,
				cv_data,
				q_data,
				dt_div_dx,
				dt_div_dy,
				dt,
				parameters);
		update(cv_data, cv_next_data, parameters);
		t += dt;

		//print_in_file(work_dir, cv_data, parameters, t);
		//std::printf("%.15lf, %.15lf\n",t, dt);
	}
	const auto finish{std::chrono::steady_clock::now()};
	const std::chrono::duration<double> elapsed_seconds{finish - start};
	std::printf("%lf\n", elapsed_seconds.count());
	
	return 0;
}