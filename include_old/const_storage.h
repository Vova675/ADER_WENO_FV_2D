#ifndef CONST_STORAGE_H_INCLUDED
#define CONST_STORAGE_H_INCLUDED

#include "Shift.h"
#include "mkl_jit_sample.h"

struct WENO_kernels_storage_t
{
	WENO_kernels_storage_t(const std::size_t dofs, const std::size_t eqs) 
		:	R_mult_u_kernel{dofs, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		,	Sigma_mult_ws_kernel{dofs, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		,	Omegas_mult_ws_kernel{dofs, eqs, eqs, eqs, dofs*eqs, eqs, 1.0, 0.0}
		{}

	Mkl_jit_sample R_mult_u_kernel{};
	Mkl_jit_sample Sigma_mult_ws_kernel{};
	Mkl_jit_sample Omegas_mult_ws_kernel{};
};

struct LST_kernels_storage_t
{
	LST_kernels_storage_t(const std::size_t dofs, const std::size_t eqs) 
		:	kappa_mult_f_kernel{dofs, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		,	mu_mult_kappa_mult_f_kernel{dofs, eqs, dofs, dofs, dofs * eqs, dofs * eqs, 1.0, 0.0}
		{}

	Mkl_jit_sample kappa_mult_f_kernel{};
	Mkl_jit_sample mu_mult_kappa_mult_f_kernel{};
};

struct ADER_kernels_storage_t
{
	ADER_kernels_storage_t(const std::size_t dofs, const std::size_t eqs) 
		:	q_L_conv_psi_1_kernel{1, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
        ,   q_R_conv_psi_0_kernel{1, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
        ,   f_rs_conv_w_kernel{1, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		,	w_conv_s_kernel{1, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
        ,   ww_conv_s_kernel{1, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		{}

	Mkl_jit_sample q_L_conv_psi_1_kernel{};
    Mkl_jit_sample q_R_conv_psi_0_kernel{};
    Mkl_jit_sample f_rs_conv_w_kernel{};

    Mkl_jit_sample w_conv_s_kernel{};
    Mkl_jit_sample ww_conv_s_kernel{};
};

struct Cells_amount_t
{
	Cells_amount_t(
		const std::size_t x, 
		const std::size_t y) 
			:	x{x}
			,	y{y}
			{}  

	std::size_t x;
	std::size_t y;
};

struct Matrix_storage_t
{
	Matrix_storage_t(Shift_t shift, const std::size_t degree, const std::size_t dofs){
		const std::size_t stancil_amount = shift.get_stencil_amount();

		const std::size_t R_size = dofs * dofs * stancil_amount;
		const std::size_t Sigma_size = dofs * dofs;
		const std::size_t weight_size = dofs;
		const std::size_t nodes_coords_size = dofs;
		const std::size_t phi_size = dofs * dofs;

		const std::size_t kappa_tilda_size = dofs * dofs;
		const std::size_t mu_tilda_size = dofs * dofs;

		const std::size_t psi_1_size = dofs;
		const std::size_t psi_0_size = dofs;
		
		Malloc(R_data, R_size);	
		Malloc(Sigma_data, Sigma_size);
		Malloc(weight_data, weight_size);
		Malloc(nodes_coords_data, nodes_coords_size);
		Malloc(phi_data, phi_size);

		Malloc(kappa_tilda_data, kappa_tilda_size);
		Malloc(mu_tilda_data, mu_tilda_size);

		Malloc(psi_0_data, psi_1_size);
        Malloc(psi_1_data, psi_0_size);

		if(
			R_data == nullptr || 
			Sigma_data == nullptr ||
			weight_data == nullptr ||
			nodes_coords_data == nullptr ||
			phi_data == nullptr ||
			kappa_tilda_data == nullptr ||
			mu_tilda_data == nullptr ||
			psi_1_data == nullptr ||
			psi_0_data == nullptr)
		{
			std::printf("Const_storage.h->Matrix_storage_t: error nullptr! \n");
			exit(-1);
		}

		char name_file_R[256];
		std::sprintf(name_file_R, "data/WENO_reconstruction_data/matrix_R/matrix_R[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_R, R_data, R_size);
		char name_file_Sigma[256];
		std::sprintf(name_file_Sigma, "data/WENO_reconstruction_data/matrix_Sigma/matrix_Sigma[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_Sigma, Sigma_data, Sigma_size);
		char name_file_weight[256];
		std::sprintf(name_file_weight, "data/matrix_mass_coeff/matrix_mass_coeff[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_weight, weight_data, weight_size);
		char name_file_nodes_coords[256];
		std::sprintf(name_file_nodes_coords, "data/matrix_nodes_coords/matrix_nodes_coords[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_nodes_coords, nodes_coords_data, nodes_coords_size);
		char name_file_phi[256];
		std::sprintf(name_file_phi, "data/matrix_phi/matrix_phi[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_phi, phi_data, phi_size);

		char file_name_kappa[128];
		std::sprintf(file_name_kappa, "data/LST_DG_data/matrix_kappa_tilda[degree=%d].dat", static_cast<int>(degree));
		reading_file(file_name_kappa, kappa_tilda_data, kappa_tilda_size);
		char file_name_mu[128];
		std::sprintf(file_name_mu, "data/LST_DG_data/matrix_mu_tilda[degree=%d].dat", static_cast<int>(degree));
		reading_file(file_name_mu, mu_tilda_data, mu_tilda_size);

		char name_file_psi_0[256];
        std::sprintf(name_file_psi_0, "data/matrix_psi_0/matrix_psi_0[degree=%d].dat", static_cast<int>(degree));
        reading_file(name_file_psi_0, psi_0_data, psi_0_size);
        char name_file_psi_1[256];
        std::sprintf(name_file_psi_1, "data/matrix_psi_1/matrix_psi_1[degree=%d].dat", static_cast<int>(degree));
        reading_file(name_file_psi_1, psi_1_data, psi_1_size);
	}

	floating_point_t* R_data = nullptr;
	floating_point_t* Sigma_data = nullptr;
	floating_point_t* weight_data = nullptr;
	floating_point_t* nodes_coords_data = nullptr;
	floating_point_t* phi_data = nullptr;

	floating_point_t* kappa_tilda_data = nullptr;
	floating_point_t* mu_tilda_data = nullptr;

	floating_point_t* psi_1_data = nullptr;
    floating_point_t* psi_0_data = nullptr;
};

class Param_storage_t
{
public:
	Param_storage_t(
		const std::size_t degree, 
		const std::size_t eqs,
		const std::size_t cv_ghost_cells,
		const std::size_t interfaces_ghost_cells,
		const Cells_amount_t inner_cells_amount,
		const Cells_amount_t interfaces_cells_amount,
		const std::pair<floating_point_t, floating_point_t> limits_x,
		const std::pair<floating_point_t, floating_point_t> limits_y,
		const floating_point_t dx,
		const floating_point_t dy) 
			:	degree{degree}
			,	dofs{degree + 1}
			,	eqs{eqs}
			,	cv_ghost_cells{cv_ghost_cells}
			,	interfaces_ghost_cells{interfaces_ghost_cells}
			,	inner_cells_amount{inner_cells_amount}
			,	interfaces_cells_amount{interfaces_cells_amount}
			,   limits_x{limits_x}
			,   limits_y{limits_y}
			,	dx{dx}
			,	dy{dy}
			,	shift{degree}
			,	matrix{shift, degree, dofs}
			,	WENO_kernels{dofs, eqs}
			,	LST_kernels{dofs, eqs}
			,	ADER_kernels{dofs, eqs}
	{
	}

	std::size_t degree;
	std::size_t dofs;
	std::size_t eqs;

	std::size_t cv_ghost_cells;
	std::size_t interfaces_ghost_cells;

	floating_point_t dx;
	floating_point_t dy;

	std::pair<floating_point_t, floating_point_t> limits_x;
	std::pair<floating_point_t, floating_point_t> limits_y;

	Cells_amount_t inner_cells_amount;
	Cells_amount_t interfaces_cells_amount;
	Shift_t shift;
	Matrix_storage_t matrix;

	WENO_kernels_storage_t WENO_kernels;
	LST_kernels_storage_t LST_kernels;
	ADER_kernels_storage_t ADER_kernels;
};



#endif