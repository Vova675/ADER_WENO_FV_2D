#ifndef TESTS_H_INCLUDED
#define TESTS_H_INCLUDED

int test_weno_reconstuction(
	const floating_point_t* restrict cv_data, 
	const floating_point_t* restrict w_data, 
	const floating_point_t* restrict matrix_weight, 
	const std::size_t inner_cells_amount, 
	[[maybe_unused]] const std::size_t cv_ghost_cells, 
	[[maybe_unused]] const std::size_t interfaces_ghost_cells)
{
	std::printf("test_weno_reconstuction: starting \n");
	const std::size_t cv_dims[] = {inner_cells_amount, eqs};
	const std::size_t w_dims[] = {inner_cells_amount, dofs, eqs};
	nd_array_data_t cv_nd_array{cv_data, cv_dims};
	nd_array_data_t w{w_data, w_dims};
	floating_point_t* reconstruction_conserved_value = static_cast<floating_point_t*>(std::malloc(eqs * sizeof(floating_point_t)));
	const std::size_t i_start = 0;//interfaces_ghost_cells;
	const std::size_t i_finish = inner_cells_amount;
	for(std::size_t cell_num = i_start;cell_num < i_finish;cell_num++)
	{
		std::printf("cell_num: %d \n", static_cast<int>(cell_num));
		for(std::size_t i = 0;i < eqs;i++)
		{
			reconstruction_conserved_value[i] = 0.0;
			for(std::size_t j = 0;j < dofs;j++)
			{
				reconstruction_conserved_value[i] += matrix_weight[j] * w.get_subarray({cell_num})[{j, i}];
			}
		}

		for(std::size_t i = 0;i < eqs;i++)
		{
			std::printf("%.15lf \t", cv_nd_array[{cell_num, i}]);
		}
		std::printf("\n");
		for(std::size_t i = 0;i < eqs;i++)
		{
			std::printf("%.15lf \t", reconstruction_conserved_value[i]);
		}
		std::printf("\n");
	}
	std::free(reconstruction_conserved_value);
	std::printf("test_weno_reconstuction: finishing \n");
	return 0;
}

int test_lst_dg_predictor(
	const floating_point_t* restrict q_data,  
	const floating_point_t* restrict w_data, 
	const floating_point_t* restrict matrix_weight, 
	const std::size_t inner_cells_amount, 
	[[maybe_unused]] const std::size_t cv_ghost_cells, 
	[[maybe_unused]] const std::size_t interfaces_ghost_cells)
{
	std::printf("test_lst_dg_predictor: starting \n");
	const std::size_t q_dims[] = {inner_cells_amount, dofs, dofs, eqs};
	const std::size_t w_dims[] = {inner_cells_amount, dofs, eqs};
	const std::size_t predicted_dims[] = {dofs, eqs};
	nd_array_data_t w_array{w_data, w_dims};
	nd_array_data_t q_array{q_data, q_dims};

	floating_point_t* reconstruction_conserved_value = static_cast<floating_point_t*>(std::malloc(eqs * sizeof(floating_point_t)));
	floating_point_t* predicted_conserved_value = static_cast<floating_point_t*>(std::malloc(eqs * dofs * sizeof(floating_point_t)));
	nd_array_data_t q_predicted{predicted_conserved_value, predicted_dims};

	const std::size_t i_start = 0;
	const std::size_t i_finish = inner_cells_amount;
	for(std::size_t cell_num = i_start;cell_num < i_finish;cell_num++)
	{
		std::printf("cell_num: %d \n", static_cast<int>(cell_num));
		for(std::size_t i = 0;i < eqs;i++)
		{
			reconstruction_conserved_value[i] = 0.0;
			for(std::size_t j = 0;j < dofs;j++)
			{
				q_predicted[{j, i}] = 0.0;
				reconstruction_conserved_value[i] += matrix_weight[j] * w_array[{cell_num, j, i}];

				for(std::size_t k = 0;k < dofs;k++)
				{
					q_predicted[{j, i}] += matrix_weight[k] * q_array[{cell_num, k, j, i}];
				}
			}
		}

		/*
		for(std::size_t i = 0;i < eqs;i++)
		{
			std::printf("%.15lf \t", q_predicted[{0, i}]);
		}
		std::printf("\n");
		*/
		/*for(std::size_t i = 0;i < dofs;i++) 
		{
			for(std::size_t j = 0;j < dofs;j++)
			{
				for(std::size_t k = 0;k < eqs;k++)
				{
					std::printf("%.15lf \t", q_array[{cell_num, i, j, k}]);
				}
				std::printf("\n");
			}
			std::printf("\n");
		}
		std::printf("\n");
		for(std::size_t i = 0;i < dofs;i++) 
		{
			for(std::size_t k = 0;k < eqs;k++)
			{
				std::printf("%.15lf \t", w_array[{cell_num, i, k}]);
			}
			std::printf("\n");
		}
		std::printf("\n");*/
		/*
		for(std::size_t i = 0;i < eqs;i++)
		{
			std::printf("%.15lf \t", reconstruction_conserved_value[i]);
		}
		*/
		//std::printf("\n");
	}
	std::free(predicted_conserved_value);
	std::free(reconstruction_conserved_value);
	std::printf("test_lst_dg_predictor: finishing \n");
	return 0;
}

int test_ader_weno_fv_scheme(
	const floating_point_t* restrict cv_prev_data,
	const floating_point_t* restrict cv_next_data,
	const std::size_t inner_cells_amount,
	const std::size_t cv_ghost_cells)
{
	std::printf("test_ader_weno_fv_scheme: starting \n");
	const std::size_t cv_dims[] = {inner_cells_amount + 2 * cv_ghost_cells, eqs};
	nd_array_data_t cv_prev_nd_array{cv_prev_data, cv_dims};
	nd_array_data_t cv_next_nd_array{cv_next_data, cv_dims};
	const std::size_t i_start = 0;//cv_ghost_cells;
	const std::size_t i_finish = cv_ghost_cells * 2 + inner_cells_amount;
	for(std::size_t i = i_start;i < i_finish;i++)
	{	
		std::printf("cell: %d \n", static_cast<int>(i));
		for(std::size_t j = 0;j < eqs;j++)
		{
			std::printf("%.15lf \t %.15lf \n", cv_prev_nd_array.get_subarray({i})[{j}], cv_next_nd_array.get_subarray({i})[{j}]);
		}
	}
	std::printf("test_ader_weno_fv_scheme: finishing \n");
	return 0;
}

void out_w(const floating_point_t* restrict w_data, const std::size_t inner_cells_amount, const std::size_t counter)
{
	const std::size_t w_dims[] = {inner_cells_amount, dofs, eqs};
	nd_array_data_t w_array{w_data, w_dims};

	const double w_dx = dx / (dofs - 1);

	for(std::size_t cell_num = 0; cell_num < inner_cells_amount; cell_num++)
	{
		char file_name[128];
	    std::sprintf(file_name, "result/w_data[cell=%zu].dat", cell_num);
	    std::FILE* file = fopen(file_name, "w");

	    double x = 0.0 + cell_num * dx;

	    for(std::size_t i = 0; i < dofs; i++){
	    	std::fprintf(file, "%.15g\t", x + i * w_dx);
    		for(std::size_t j = 0; j < eqs; j++){
    			std::fprintf(file, "%.15g\t",  w_array[{cell_num, i, j}]);
		    }
		    std::fprintf(file, "\n");
    	}
    	std::fclose(file);
	}
}


#endif 