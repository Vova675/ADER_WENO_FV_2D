#ifndef ADER_FV_SCHEME_H_INCLUDED
#define ADER_FV_SCHEME_H_INCLUDED

class ADER_WENO_FV_interfaces_terms_calculator_t
{
public:
	ADER_WENO_FV_interfaces_terms_calculator_t(){}

    ~ADER_WENO_FV_interfaces_terms_calculator_t() noexcept{}

    void set_terms(
        Array_t& f_xi_data, 
        Array_t& f_eta_data,
        const Array_t &q_data, 
        const floating_point_t dt_div_dx,
        const floating_point_t dt_div_dy,
        const Parameters_t& params)
    {
        set_xi_terms(f_xi_data, q_data, dt_div_dx, params);
        set_eta_terms(f_eta_data, q_data, dt_div_dy, params);
    }

    void set_xi_terms(
        Array_t& f_xi_data, 
        const Array_t& q_data, 
        const floating_point_t dt_div_dx,
        const Parameters_t& params)
    {

        const std::size_t f_xi_dims[] = {params.interfaces_cells_amount.x, params.inner_cells_amount.y, params.eqs};
        const std::size_t q_dims[] = {
            params.inner_cells_amount.x + 2 * params.interfaces_ghost_cells,
            params.inner_cells_amount.y + 2 * params.interfaces_ghost_cells, 
            params.dofs,
            params.dofs, 
            params.dofs, 
            params.eqs};
        nd_array_data_t f_xi_array{f_xi_data.get_ptr(), f_xi_dims};
        nd_array_data_t q_array{q_data.get_ptr(), q_dims};

        const std::size_t i_start = 0;
        const std::size_t i_finish = params.interfaces_cells_amount.x;
        const std::size_t j_start = 0;
        const std::size_t j_finish = params.inner_cells_amount.y;

        for (std::size_t i = i_start; i < i_finish; i++) {   
            for(std::size_t j = j_start; j < j_finish; j++){
                const std::size_t q_cell_index_left = i;
                const std::size_t q_cell_index_right = q_cell_index_left + 1;
                ///std::printf("%zu\t%zu\n", i, j);
                set_xi_terms_in_interfase(
                    f_xi_array.get_subarray({i, j}).get_ptr(), 
                    q_array.get_subarray({q_cell_index_left, j + params.interfaces_ghost_cells}).get_ptr(),
                    q_array.get_subarray({q_cell_index_right, j + params.interfaces_ghost_cells}).get_ptr(),
                    dt_div_dx,
                    params);
            }
        }
        ///exit(-1);
    }

    void set_eta_terms(
        Array_t &f_eta_data,
        const Array_t &q_data, 
        const floating_point_t dt_div_dy,
        const Parameters_t& params)
    {
        const std::size_t f_eta_dims[] = {params.inner_cells_amount.x, params.interfaces_cells_amount.y, params.eqs};
        const std::size_t q_dims[] = {
            params.inner_cells_amount.x + 2 * params.interfaces_ghost_cells,
            params.inner_cells_amount.y + 2 * params.interfaces_ghost_cells, 
            params.dofs,
            params.dofs, 
            params.dofs, 
            params.eqs};
        nd_array_data_t f_eta_array{f_eta_data.get_ptr(), f_eta_dims};
        nd_array_data_t q_array{q_data.get_ptr(), q_dims};

        const std::size_t i_start = 0;
        const std::size_t i_finish = params.inner_cells_amount.x;
        const std::size_t j_start = 0;
        const std::size_t j_finish = params.interfaces_cells_amount.y;

        for (std::size_t i = i_start; i < i_finish; i++) {   
            for(std::size_t j = j_start; j < j_finish; j++){
                const std::size_t q_cell_index_left = j;
                const std::size_t q_cell_index_right = q_cell_index_left + 1;
                ///std::printf("%zu\t%zu\n", i, j);
                set_eta_terms_in_interfase(
                    f_eta_array.get_subarray({i, j}).get_ptr(), 
                    q_array.get_subarray({i + params.interfaces_ghost_cells, q_cell_index_left}).get_ptr(),
                    q_array.get_subarray({i + params.interfaces_ghost_cells, q_cell_index_right}).get_ptr(),
                    dt_div_dy,
                    params);
            }
        }
    }

    void set_xi_terms_in_interfase(
        floating_point_t* const restrict f_xi_data, 
        const floating_point_t* const restrict q_l, 
        const floating_point_t* const restrict q_r, 
        const floating_point_t dt_div_dx,
        const Parameters_t& params)
    {
        ///===============================calc q_l, q_r(jit version)===============================
        const std::size_t psi_dims[] = {params.dofs};
        const std::size_t q_dims[] = {params.dofs, params.dofs, params.eqs};
        const std::size_t q_input_dims[] = {params.dofs, params.dofs, params.dofs, params.eqs};
        Array_t q_L_conv_psi_1_data(get_disp(q_dims));
        Array_t q_R_conv_psi_0_data(get_disp(q_dims));
        nd_array_data_t psi_1_array{params.matrix.psi_1_data.get_ptr(), psi_dims};
        nd_array_data_t psi_0_array{params.matrix.psi_0_data.get_ptr(), psi_dims};
        nd_array_data_t q_L_input_array{q_l, q_input_dims};
        nd_array_data_t q_R_input_array{q_r, q_input_dims};
        nd_array_data_t q_L_array{q_L_conv_psi_1_data.get_ptr(), q_dims};
        nd_array_data_t q_R_array{q_R_conv_psi_0_data.get_ptr(), q_dims};

        ///Без Blas
        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                for(std::size_t p1 = 0; p1 < params.dofs; p1++){
                    for(std::size_t k = 0; k < params.eqs; k++){
                        q_L_array[{k0, k2, k}] += q_L_input_array[{k0, p1, k2, k}] * psi_1_array[{p1}];
                        q_R_array[{k0, k2, k}] += q_R_input_array[{k0, p1, k2, k}] * psi_0_array[{p1}];
                    }
                }
            }
        }

        /*for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                params.ADER_kernels.q_L_conv_psi_1_kernel.gemm(
                    q_L_input_array.get_subarray({k0, 0, k2}).get_ptr(),
                    psi_1_array.get_ptr(),
                    q_L_array.get_subarray({k0, k2}).get_ptr()
                    );
            }
        }

        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                params.ADER_kernels.q_R_conv_psi_0_kernel.gemm(
                    q_R_input_array.get_subarray({k0, 0, k2}).get_ptr(),
                    psi_0_array.get_ptr(),
                    q_R_array.get_subarray({k0, k2}).get_ptr()
                    );
            }
        }*/

        ///Blas
        /*Mkl_jit_sample Q_L_mult_psi_1_kernel{
                params.dofs * params.eqs, 1, params.dofs, 
                params.dofs, 1, params.eqs, 1.0, 0.0};
        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                Q_L_mult_psi_1_kernel.gemm(
                    q_L_input_array.get_subarray({k0, 0, k2}).get_ptr(),
                    psi_1_array.get_ptr(),
                    q_L_array.get_subarray({k0, k2}).get_ptr()
                    );
            }
        }*/

        /*Mkl_jit_sample Q_R_mult_psi_0_kernel{
                params.dofs * params.eqs, 1, params.dofs, 
                params.dofs, 1, params.eqs, 1.0, 0.0};
        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                Q_L_mult_psi_1_kernel.gemm(
                    q_R_input_array.get_subarray({k0, 0, k2}).get_ptr(),
                    psi_0_array.get_ptr(),
                    q_R_array.get_subarray({k0, k2}).get_ptr()
                    );
            }
        }*/

        ///===============================calc f_rs_ws (jit version)===============================
        const std::size_t f_rs_dims[] = {params.dofs, params.dofs, params.eqs};
        Array_t f_rs_ws_data(get_disp(f_rs_dims));
        nd_array_data_t f_rs_array{f_rs_ws_data.get_ptr(), f_rs_dims}; 

        for (std::size_t k1 = 0; k1 < params.dofs; k1++) {
            for (std::size_t k2 = 0; k2 < params.dofs; k2++) {
                HLLE_xi_Riemann_solver(
                    f_rs_array.get_subarray({k1, k2}).get_ptr(), 
                    q_L_array.get_subarray({k1, k2}).get_ptr(), 
                    q_R_array.get_subarray({k1, k2}).get_ptr(),
                    dt_div_dx,
                    params);
            }
        }

        ///===============================calc f (jit version)===============================
        const std::size_t f_xi_dims[] = {params.eqs};
        const std::size_t weight_dims[] = {params.dofs};
        nd_array_data_t weight_array{params.matrix.weight_data.get_ptr(), weight_dims};
        nd_array_data_t f_xi_array{f_xi_data, f_xi_dims};

        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                const floating_point_t mult = weight_array[{k0}] * weight_array[{k2}];
                for(std::size_t k = 0; k < params.eqs; k++){
                    f_xi_array[{k}] += mult * f_rs_array[{k0, k2, k}];
                }
            }
        }

    }

    void set_eta_terms_in_interfase(
        floating_point_t* const restrict &f_eta_data, 
        const floating_point_t* const restrict q_l, 
        const floating_point_t* const restrict q_r, 
        const floating_point_t dt_div_dy,
        const Parameters_t& params)
    {
        ///===============================calc q_l, q_r(jit version)===============================
        const std::size_t psi_dims[] = {params.dofs};
        const std::size_t q_dims[] = {params.dofs, params.dofs, params.eqs};
        const std::size_t q_input_dims[] = {params.dofs, params.dofs, params.dofs, params.eqs};
        Array_t q_L_conv_psi_1_data(get_disp(q_dims));
        Array_t q_R_conv_psi_0_data(get_disp(q_dims));
        nd_array_data_t psi_1_array{params.matrix.psi_1_data.get_ptr(), psi_dims};
        nd_array_data_t psi_0_array{params.matrix.psi_0_data.get_ptr(), psi_dims};
        nd_array_data_t q_L_input_array{q_l, q_input_dims};
        nd_array_data_t q_R_input_array{q_r, q_input_dims};
        nd_array_data_t q_L_array{q_L_conv_psi_1_data.get_ptr(), q_dims};
        nd_array_data_t q_R_array{q_R_conv_psi_0_data.get_ptr(), q_dims};

        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k1 = 0; k1 < params.dofs; k1++){
                for(std::size_t p2 = 0; p2 < params.dofs; p2++){
                    for(std::size_t k = 0; k < params.eqs; k++){
                        q_L_array[{k0, k1, k}] += q_L_input_array[{k0, k1, p2, k}] * psi_1_array[{p2}];
                        q_R_array[{k0, k1, k}] += q_R_input_array[{k0, k1, p2, k}] * psi_0_array[{p2}];
                    }
                }
            }
        }

        ///===============================calc f_rs_ws (jit version)===============================
        const std::size_t f_rs_dims[] = {params.dofs, params.dofs, params.eqs};
        Array_t f_rs_ws_data(get_disp(f_rs_dims));
        nd_array_data_t f_rs_array{f_rs_ws_data.get_ptr(), f_rs_dims}; 

        for (std::size_t k1 = 0; k1 < params.dofs; k1++) {
            for (std::size_t k2 = 0; k2 < params.dofs; k2++) {
                //std::printf("%zu,%zu;\n", k1, k2);
                HLLE_eta_Riemann_solver(
                    f_rs_array.get_subarray({k1, k2}).get_ptr(), 
                    q_L_array.get_subarray({k1, k2}).get_ptr(), 
                    q_R_array.get_subarray({k1, k2}).get_ptr(),
                    dt_div_dy,
                    params);
            }
        }

        ///===============================calc f (jit version)===============================
        const std::size_t f_eta_dims[] = {params.eqs};
        const std::size_t weight_dims[] = {params.dofs};
        nd_array_data_t weight_array{params.matrix.weight_data.get_ptr(), weight_dims};
        nd_array_data_t f_eta_array{f_eta_data, f_eta_dims};
        
        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k1 = 0; k1 < params.dofs; k1++){
                const floating_point_t mult = weight_array[{k0}] * weight_array[{k1}];
                for(std::size_t k = 0; k < params.eqs; k++){
                    f_eta_array[{k}] += mult * f_rs_array[{k0, k1, k}];
                }
            }
        }
    }

    void make_update(
        Array_t &u_next, 
        const Array_t &f_xi_data,
        const Array_t &f_eta_data,
        const Parameters_t& params)
    {
        const std::size_t u_dims[] = {
            params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
            params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
            params.eqs};
        const std::size_t f_xi_dims[] = {
            params.interfaces_cells_amount.x, 
            params.inner_cells_amount.y, 
            params.eqs};
        const std::size_t f_eta_dims[] = {
            params.inner_cells_amount.x, 
            params.interfaces_cells_amount.y, 
            params.eqs};

        nd_array_data_t u_next_array{u_next.get_ptr(), u_dims};
        nd_array_data_t f_xi_array{f_xi_data.get_ptr(), f_xi_dims};
        nd_array_data_t f_eta_array{f_eta_data.get_ptr(), f_eta_dims};

        for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
            for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y; cell_num_y++){
                const std::size_t interface_index_left = cell_num_x;
                const std::size_t interface_index_right = interface_index_left + 1;
                const std::size_t interface_index_bot = cell_num_y;
                const std::size_t interface_index_top = interface_index_bot + 1;

                for(std::size_t k = 0; k < params.eqs; k++){
                    u_next_array[{params.cv_ghost_cells + cell_num_x, params.cv_ghost_cells + cell_num_y, k}] -= 
                        f_xi_array[{interface_index_right, cell_num_y, k}] - f_xi_array[{interface_index_left, cell_num_y, k}] + 
                        f_eta_array[{cell_num_x, interface_index_top, k}] - f_eta_array[{cell_num_x, interface_index_bot, k}];

                }
            }
        }
    }

private:

    Primitive_variables_t get_Roe_averaging(
        const Primitive_variables_t& pv_ls,
        const Primitive_variables_t& pv_rs)
    {
        assert(pv_ls.rho >= 0.0);
        assert(pv_rs.rho >= 0.0);

        const floating_point_t rho_ls_sqrt = std::sqrt(pv_ls.rho);
        const floating_point_t rho_rs_sqrt = std::sqrt(pv_rs.rho);

        const floating_point_t roe_rho = rho_ls_sqrt * rho_rs_sqrt;
        const floating_point_t roe_denom = rho_ls_sqrt + rho_rs_sqrt;

        const floating_point_t roe_u_x = (rho_ls_sqrt * pv_ls.u_x + rho_rs_sqrt * pv_rs.u_x) / roe_denom;
        const floating_point_t roe_u_y = (rho_ls_sqrt * pv_ls.u_y + rho_rs_sqrt * pv_rs.u_y) / roe_denom;
        const floating_point_t roe_e = (rho_ls_sqrt * pv_ls.e + rho_rs_sqrt * pv_rs.e) / roe_denom;

        const floating_point_t roe_eps = roe_e - floating_point_t(0.5) * (roe_rho * (roe_u_x * roe_u_x + roe_u_y * roe_u_y));
        const floating_point_t roe_p = gamma_minus_one * roe_eps;

        return {.rho = roe_rho, .p = roe_p, .u_x = roe_u_x, .u_y = roe_u_y, .eps = roe_eps, .e = roe_e};
    }

    int HLLE_xi_Riemann_solver(
        floating_point_t* const restrict f_xi_rs, 
        const floating_point_t* const restrict q_l, 
        const floating_point_t* const restrict q_r,
        const floating_point_t dt_div_dx,
        const Parameters_t& params)
    {
        const std::size_t f_dims[] = {params.eqs};
        Array_t f_l(get_disp(f_dims));
        Array_t f_r(get_disp(f_dims));

        set_flux_terms_xi(f_l.get_ptr(), q_l);
        set_flux_terms_xi(f_r.get_ptr(), q_r);

        using init_list_t = std::initializer_list<floating_point_t>;

        auto min_3_values = [](const init_list_t& values) -> floating_point_t
        {
            return std::min(values);
        };

        auto max_3_values = [](const init_list_t& values) -> floating_point_t
        {
            return std::max(values);
        };
        //std::printf("%lf \t %lf \t %lf \n", q_r[0], q_r[1], q_r[2]);
        const Primitive_variables_t pv_ls = get_primitive_variables(q_l);
        const Primitive_variables_t pv_rs = get_primitive_variables(q_r);
        const Primitive_variables_t pv_roe = get_Roe_averaging(pv_ls, pv_rs);

        const floating_point_t c_ls = get_sound_speed(pv_ls.rho, pv_ls.p);
        const floating_point_t c_rs = get_sound_speed(pv_rs.rho, pv_rs.p);
        const floating_point_t c_roe = get_sound_speed(pv_roe.rho, pv_roe.p);

        const floating_point_t a_p =
            max_3_values({pv_rs.u_x + c_rs, pv_roe.u_x + c_roe, floating_point_t(0.0)});

        const floating_point_t a_m =
            min_3_values({pv_ls.u_x - c_ls, pv_roe.u_x - c_roe, floating_point_t(0.0)});

        constexpr floating_point_t eps_denom =
            floating_point_t(10) * std::numeric_limits<floating_point_t>::epsilon();

        const floating_point_t denom = a_p - a_m + eps_denom;

        for (std::size_t i = 0; i < params.eqs;i++) 
        {
            f_xi_rs[i] = (
                (a_p * f_l[i] - a_m * f_r[i]) +
                ((a_m * a_p) * (q_r[i] - q_l[i]))
            ) / denom;

            f_xi_rs[i] *= dt_div_dx;
        }
        return 0;
    }

    int HLLE_eta_Riemann_solver(
        floating_point_t* const restrict f_eta_rs, 
        const floating_point_t* const restrict q_l, 
        const floating_point_t* const restrict q_r,
        const floating_point_t dt_div_dy,
        const Parameters_t& params)
    {
        const std::size_t f_dims[] = {params.eqs};
        Array_t f_l(get_disp(f_dims));
        Array_t f_r(get_disp(f_dims));

        set_flux_terms_eta(f_l.get_ptr(), q_l);
        set_flux_terms_eta(f_r.get_ptr(), q_r);

        using init_list_t = std::initializer_list<floating_point_t>;

        auto min_3_values = [](const init_list_t& values) -> floating_point_t
        {
            return std::min(values);
        };

        auto max_3_values = [](const init_list_t& values) -> floating_point_t
        {
            return std::max(values);
        };
        //std::printf("%lf \t %lf \t %lf \n", q_r[0], q_r[1], q_r[2]);
        const Primitive_variables_t pv_ls = get_primitive_variables(q_l);
        const Primitive_variables_t pv_rs = get_primitive_variables(q_r);
        const Primitive_variables_t pv_roe = get_Roe_averaging(pv_ls, pv_rs);

        const floating_point_t c_ls = get_sound_speed(pv_ls.rho, pv_ls.p);
        const floating_point_t c_rs = get_sound_speed(pv_rs.rho, pv_rs.p);
        const floating_point_t c_roe = get_sound_speed(pv_roe.rho, pv_roe.p);

        const floating_point_t a_p =
            max_3_values({pv_rs.u_y + c_rs, pv_roe.u_y + c_roe, floating_point_t(0.0)});

        const floating_point_t a_m =
            min_3_values({pv_ls.u_y - c_ls, pv_roe.u_y - c_roe, floating_point_t(0.0)});

        constexpr floating_point_t eps_denom =
            floating_point_t(10) * std::numeric_limits<floating_point_t>::epsilon();

        const floating_point_t denom = a_p - a_m + eps_denom;

        for (std::size_t i = 0; i < params.eqs;i++) 
        {
            f_eta_rs[i] = (
                (a_p * f_l[i] - a_m * f_r[i]) +
                ((a_m * a_p) * (q_r[i] - q_l[i]))
            ) / denom;

            f_eta_rs[i] *= dt_div_dy;
        }
        return 0;
    }
};

class ADER_WENO_FV_source_terms_updater_t
{
public:

	ADER_WENO_FV_source_terms_updater_t(){}

    ~ADER_WENO_FV_source_terms_updater_t() noexcept{}

	void make_update(
        Array_t &u_next, 
        const Array_t &u_prev, 
        const Array_t &q_data, 
        const floating_point_t dt,
        const Parameters_t& params)
	{
        const std::size_t cv_prev_dims[] = {
            params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
            params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
            params.eqs};
        const std::size_t cv_next_dims[] = {
            params.inner_cells_amount.x + 2 * params.cv_ghost_cells,
            params.inner_cells_amount.y + 2 * params.cv_ghost_cells,
            params.eqs};
        const std::size_t q_dims[] = {
            params.inner_cells_amount.x + 2 * params.interfaces_ghost_cells,
            params.inner_cells_amount.y + 2 * params.interfaces_ghost_cells,
            params.dofs,
            params.dofs,
            params.dofs,
            params.eqs};
        nd_array_data_t u_prev_array{u_prev.get_ptr(), cv_prev_dims};
        nd_array_data_t u_next_array{u_next.get_ptr(), cv_next_dims};
        nd_array_data_t q_array{q_data.get_ptr(), q_dims};

        for(std::size_t cell_num_x = 0; cell_num_x < params.inner_cells_amount.x; cell_num_x++){
            for(std::size_t cell_num_y = 0; cell_num_y < params.inner_cells_amount.y; cell_num_y++){
                make_update_in_cell(
                    u_next_array.get_subarray({params.cv_ghost_cells + cell_num_x, params.cv_ghost_cells + cell_num_y}).get_ptr(),
                    u_prev_array.get_subarray({params.cv_ghost_cells + cell_num_x, params.cv_ghost_cells + cell_num_y}).get_ptr(),
                    q_array.get_subarray({params.interfaces_ghost_cells + cell_num_x, params.interfaces_ghost_cells + cell_num_y}).get_ptr(),
                    dt,
                    params);
            }
        }
	}

    void make_update_in_cell(
        floating_point_t* const restrict &u_next, 
        const floating_point_t* const restrict u_prev, 
        const floating_point_t* const restrict q_data, 
        const floating_point_t dt,
        const Parameters_t& params)
    {
        ///===============================calc source terms===============================
        const std::size_t s_dims[] = {
            params.dofs, 
            params.dofs,
            params.dofs,
            params.eqs};
        const std::size_t q_dims[] = {
            params.dofs,
            params.dofs,
            params.dofs,
            params.eqs};
            Array_t s_data(get_disp(s_dims));
        nd_array_data_t s_array{s_data.get_ptr(), s_dims};
        nd_array_data_t q_array{q_data, q_dims};
        for(std::size_t p0 = 0; p0 < params.dofs; p0++){
            for(std::size_t p1 = 0; p1 < params.dofs; p1++){   
                for(std::size_t p2 = 0; p2 < params.dofs; p2++){ 
                    set_rescaled_source_terms(
                        s_array.get_subarray({p0, p1, p2}).get_ptr(), 
                        q_array.get_subarray({p0, p1, p2}).get_ptr(),
                        dt,
                        params.eqs);
                }
            }
        }

        ///===============================calc w*w*w*s (jit version)===============================
        const std::size_t weight_dims[] = {params.dofs};
        const std::size_t swww_dims[] = {
            params.eqs};
        Array_t swww_data(get_disp(swww_dims));
        nd_array_data_t swww_array{swww_data.get_ptr(), swww_dims};
        nd_array_data_t weight_array{params.matrix.weight_data.get_ptr(), weight_dims};

        for(std::size_t k0 = 0; k0 < params.dofs; k0++){
            for(std::size_t k1 = 0; k1 < params.dofs; k1++){
                for(std::size_t k2 = 0; k2 < params.dofs; k2++){
                    for(std::size_t k = 0; k < params.eqs; k++){
                        swww_array[{k}] += weight_array[{k0}] * weight_array[{k1}] * weight_array[{k2}] * s_array[{k0, k1, k2, k}];
                    }
                }
            }
        }

        ///===============================calc u_next (jit version)===============================
        const std::size_t u_prev_dims[] = {params.eqs};
        const std::size_t u_next_dims[] = {params.eqs};
        nd_array_data_t u_prev_array{u_prev, u_prev_dims};
        nd_array_data_t u_next_array{u_next, u_next_dims};
        for(std::size_t k = 0; k < params.eqs; k++){
            u_next_array[{k}] = u_prev_array[{k}] + swww_array[{k}];
        }

    }

private:
};

class ADER_WENO_FV_integrator_t
{
public:
    ADER_WENO_FV_integrator_t()
        :   term_calc{}
        ,   source_calc{}
    {}

    ~ADER_WENO_FV_integrator_t() noexcept{}

    void set_solution(
        Array_t &u_next, 
        const Array_t &u_prev, 
        const Array_t &q_data,
        const floating_point_t dt_div_dx,
        const floating_point_t dt_div_dy,
        const floating_point_t dt,
        const Parameters_t& params)
    {
        const std::size_t f_xi_dims[] = {params.interfaces_cells_amount.x, params.inner_cells_amount.y, params.eqs};
        const std::size_t f_eta_dims[] = {params.inner_cells_amount.x, params.interfaces_cells_amount.y, params.eqs};
        Array_t f_xi_data(get_disp(f_xi_dims));
        Array_t f_eta_data(get_disp(f_eta_dims));
    	source_calc.make_update(u_next, u_prev, q_data, dt, params);
        term_calc.set_terms(f_xi_data, f_eta_data, q_data, dt_div_dx, dt_div_dy, params);
        term_calc.make_update(u_next, f_xi_data, f_eta_data, params);
    }

private:
    ADER_WENO_FV_interfaces_terms_calculator_t term_calc;
    ADER_WENO_FV_source_terms_updater_t source_calc;
};

#endif