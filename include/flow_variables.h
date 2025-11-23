#ifndef FLOW_VARIABLES_H_INCLUDED
#define FLOW_VARIABLES_H_INCLUDED

Primitive_variables_t get_primitive_variables(
        const floating_point_t rho,
        const floating_point_t p,
        const floating_point_t u_x,
        const floating_point_t u_y);
Primitive_variables_t get_primitive_variables(const floating_point_t* const restrict u);

floating_point_t get_sound_speed(const floating_point_t rho, const floating_point_t p)
{
    if(p < 0.0)
    {
        std::printf("%lf \n", p);
    }
    if(rho < 0.0)
    {
        std::printf("%lf \n", rho);
    }

    assert(rho >= 0.0);
    assert(p >= 0.0);

    return std::sqrt(substance_gamma * p / rho);
}

floating_point_t get_time_step(
	const Array_t &cv_data, 
	const Parameters_t& params)
{
	nd_array_data_t cv_nd_array{cv_data.get_ptr(), params.dims.cv_dims};
	floating_point_t lambda_abs_max_x = 0.0;
	floating_point_t lambda_abs_max_y = 0.0;

	for (std::size_t cell_x = 0; cell_x < params.inner_cells_amount.x; ++cell_x) {
		for (std::size_t cell_y = 0; cell_y < params.inner_cells_amount.y; ++cell_y) {
			//std::printf("cell: %zu \t %lf \t %lf \t %lf \n", cell, cv_nd_array[{cell + cv_ghost_cells, 0}], cv_nd_array[{cell + cv_ghost_cells, 1}], cv_nd_array[{cell + cv_ghost_cells, 2}]);
			const Primitive_variables_t pv =
				get_primitive_variables(cv_nd_array.get_subarray({cell_x + params.cv_ghost_cells, cell_y + params.cv_ghost_cells}).get_ptr());

			const floating_point_t c = get_sound_speed(pv.rho, pv.p);

			const floating_point_t lambda_abs_local_x = std::abs(pv.u_x) + c;
			const floating_point_t lambda_abs_local_y = std::abs(pv.u_y) + c;

			lambda_abs_max_x = std::max(lambda_abs_max_x, lambda_abs_local_x);
			lambda_abs_max_y = std::max(lambda_abs_max_y, lambda_abs_local_y);
		}
	}
	const floating_point_t time_step_x = CFL_number * params.dx / lambda_abs_max_x;
	const floating_point_t time_step_y = CFL_number * params.dy / lambda_abs_max_y;

	std::size_t space_dims = 2;
	const floating_point_t time_step = std::min(time_step_x, time_step_y);

	return time_step / space_dims;
}

Primitive_variables_t get_primitive_variables(
        const floating_point_t rho,
        const floating_point_t p,
        const floating_point_t u_x,
        const floating_point_t u_y)
{
    const floating_point_t eps = p / gamma_minus_one;

    const floating_point_t e = eps + floating_point_t(0.5) * rho * (u_x * u_x + u_y * u_y);

    return {.rho = rho, .p = p, .u_x = u_x, .u_y = u_y, .eps = eps, .e = e};
}

Primitive_variables_t get_primitive_variables(const floating_point_t* const restrict u)
{
    const floating_point_t rho = u[0];
	const floating_point_t u_x = u[1]/u[0];
	const floating_point_t u_y = u[2]/u[0];
	const floating_point_t e = u[3];
	const floating_point_t eps = u[3] - floating_point_t(0.5) * u[0] * (u_x * u_x + u_y * u_y);
	const floating_point_t p = gamma_minus_one * eps;

    return {.rho = rho, .p = p, .u_x = u_x, .u_y = u_y, .eps = eps, .e = e};
}

void set_flux_terms_xi(floating_point_t* const restrict &f, const floating_point_t* const restrict u) noexcept
{
	const floating_point_t u_x = u[1] / u[0];
	const floating_point_t u_y = u[2] / u[0];

    const floating_point_t v_sqr = u_x * u_x + u_y * u_y;

    const floating_point_t e_kin = u[0] * v_sqr / 2.0;
    const floating_point_t eps = u[3] - e_kin;
    const floating_point_t p = gamma_minus_one * eps;

	f[0] = u[1];
	f[1] = u[0] * u_x * u_x + gamma_minus_one * (u[3] - u[0] / 2.0 * (u_x * u_x + u_y * u_y));
	f[2] = u[0] * u_x * u_y;
	f[3] = u_x * (substance_gamma * u[3] - gamma_minus_one * u[0] / 2.0 * (u_x * u_x + u_y * u_y));

    #ifdef USE_IC_ZND
    f[0] = u[1];
    f[1] = u[1] * u_x + p;
    f[2] = u[2] * u_x;
    f[3] = (u[3] + p) * u_x;
    f[4] = u[1] * u[4] / u[0];
    f[5] = u[1] * u[5] / u[0];
    #endif
}

void set_flux_terms_eta(floating_point_t* const restrict &f, const floating_point_t* const restrict u) noexcept
{
	const floating_point_t u_x = u[1] / u[0];
	const floating_point_t u_y = u[2] / u[0];

    const floating_point_t v_sqr = u_x * u_x + u_y * u_y;

    const floating_point_t e_kin = u[0] * v_sqr / 2.0;
    const floating_point_t eps = u[3] - e_kin;
    const floating_point_t p = gamma_minus_one * eps;

	f[0] = u[2];
	f[1] = u[0] * u_x * u_y;
	f[2] = u[0] * u_y * u_y + gamma_minus_one * (u[3] - u[0] / 2.0 * (u_x * u_x + u_y * u_y));
	f[3] = u_y * (substance_gamma * u[3] - gamma_minus_one * u[0] / 2.0 * (u_x * u_x + u_y * u_y));
	
    #ifdef USE_IC_ZND
    f[0] = u[2];
    f[1] = u[1] * u_y;
    f[2] = u[2] * u_y + p;
    f[3] = (u[3] + p) * u_y;
    f[4] = u[2] * u[4] / u[0];
    f[5] = u[2] * u[5] / u[0];
    #endif
}

void set_source_terms(floating_point_t* const restrict &s, [[maybe_unused]] const floating_point_t* const restrict u) noexcept
{
	s[0] = 0.0;
	s[1] = 0.0;
	s[2] = 0.0;
	s[3] = 0.0;
	
	#ifdef USE_IC_ZND
	const Primitive_variables_t pv = get_primitive_variables(u);
	const floating_point_t T = pv.p / (q * pv.rho);
	const floating_point_t k = (T >= T_ign) ? 1.0 / tau_0 : 0.0;
	const floating_point_t w_rho = k * u[4];
	s[0] = 0.0;
    s[1] = 0.0;
    s[2] = 0.0;
    s[3] = q * w_rho;
    s[4] = -w_rho;
    s[5] = w_rho;
    #endif
}

void set_rescaled_flux_terms_xi(floating_point_t* const restrict &f, const floating_point_t* const restrict u, const floating_point_t dt_div_dx, const std::size_t eqs) noexcept
{
	set_flux_terms_xi(f, u);
	for (std::size_t i = 0; i < eqs; ++i) {
		f[i] *= dt_div_dx;
	}
}

void set_rescaled_flux_terms_eta(floating_point_t* const restrict &f, const floating_point_t* const restrict u, const floating_point_t dt_div_dy, const std::size_t eqs) noexcept
{
	set_flux_terms_eta(f, u);
	for (std::size_t i = 0; i < eqs; ++i) {
		f[i] *= dt_div_dy;
	}
}

void set_rescaled_source_terms(floating_point_t* const restrict &s, [[maybe_unused]] const floating_point_t* const restrict u, const floating_point_t dt, const std::size_t eqs) noexcept
{
	set_source_terms(s, u);
	for (std::size_t i = 0; i < eqs; ++i) {
		s[i] *= dt;
	}
}

#endif