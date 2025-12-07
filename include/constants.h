#ifndef CONSTANTS_H_INCLUDED
#define CONSTANTS_H_INCLUDED

#include "shift.h"
#include "basic_func.h"
#include "array_t.h"
#include "mkl_jit_sample.h"

struct Cells_amount_t
{
	Cells_amount_t()
		:	x{0}
		,	y{0}
		{}	
	
	Cells_amount_t(
		const std::size_t x, 
		const std::size_t y) 
			:	x{x}
			,	y{y}
			{}  

	std::size_t x;
	std::size_t y;
};

struct Matrices_t
{
	Matrices_t()
	{}

	Matrices_t(Shift_t shift, const std::size_t degree, const std::size_t dofs)
		:	R_data{dofs * dofs * shift.get_stencil_amount()}
		,	Sigma_data{dofs * dofs}
		,	weight_data{dofs}
		,	nodes_coords_data{dofs}
		,	phi_data{dofs * dofs}
		,	kappa_tilda_data{dofs * dofs}
		,	mu_tilda_data{dofs * dofs}
		,	psi_1_data{dofs}
		,	psi_0_data{dofs}
	{

		if(
			R_data.get_ptr() == nullptr || 
			Sigma_data.get_ptr() == nullptr ||
			weight_data.get_ptr() == nullptr ||
			nodes_coords_data.get_ptr() == nullptr ||
			phi_data.get_ptr() == nullptr ||
			kappa_tilda_data.get_ptr() == nullptr ||
			mu_tilda_data.get_ptr() == nullptr ||
			psi_1_data.get_ptr() == nullptr ||
			psi_0_data.get_ptr() == nullptr)
		{
			std::printf("Const_storage.h->Matrix_storage_t: error nullptr! \n");
			exit(-1);
		}
		char name_file_R[256];
		std::sprintf(name_file_R, "data/WENO_reconstruction_data/matrix_R/matrix_R[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_R, R_data.get_ptr(), R_data.get_size());
		char name_file_Sigma[256];
		std::sprintf(name_file_Sigma, "data/WENO_reconstruction_data/matrix_Sigma/matrix_Sigma[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_Sigma, Sigma_data.get_ptr(), Sigma_data.get_size());
		char name_file_weight[256];
		std::sprintf(name_file_weight, "data/matrix_mass_coeff/matrix_mass_coeff[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_weight, weight_data.get_ptr(), weight_data.get_size());
		char name_file_nodes_coords[256];
		std::sprintf(name_file_nodes_coords, "data/matrix_nodes_coords/matrix_nodes_coords[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_nodes_coords, nodes_coords_data.get_ptr(), nodes_coords_data.get_size());
		char name_file_phi[256];
		std::sprintf(name_file_phi, "data/matrix_phi/matrix_phi[degree=%d].dat", static_cast<int>(degree));
		reading_file(name_file_phi, phi_data.get_ptr(), phi_data.get_size());

		char file_name_kappa[128];
		std::sprintf(file_name_kappa, "data/LST_DG_data/matrix_kappa_tilda[degree=%d].dat", static_cast<int>(degree));
		reading_file(file_name_kappa, kappa_tilda_data.get_ptr(), kappa_tilda_data.get_size());
		char file_name_mu[128];
		std::sprintf(file_name_mu, "data/LST_DG_data/matrix_mu_tilda[degree=%d].dat", static_cast<int>(degree));
		reading_file(file_name_mu, mu_tilda_data.get_ptr(), mu_tilda_data.get_size());

		char name_file_psi_0[256];
        std::sprintf(name_file_psi_0, "data/matrix_psi_0/matrix_psi_0[degree=%d].dat", static_cast<int>(degree));
        reading_file(name_file_psi_0, psi_0_data.get_ptr(), psi_0_data.get_size());
        char name_file_psi_1[256];
        std::sprintf(name_file_psi_1, "data/matrix_psi_1/matrix_psi_1[degree=%d].dat", static_cast<int>(degree));
        reading_file(name_file_psi_1, psi_1_data.get_ptr(), psi_1_data.get_size());
	}

	Array_t R_data;
	Array_t Sigma_data;
	Array_t weight_data;
	Array_t nodes_coords_data;
	Array_t phi_data;

	Array_t kappa_tilda_data;
	Array_t mu_tilda_data;

	Array_t psi_1_data;
    Array_t psi_0_data;
};

struct Dims_t
{
	Dims_t(
		const Cells_amount_t inner_cells_amount, 
		const std::size_t cv_ghost_cells, 
		const std::size_t interfaces_ghost_cells,
		const std::size_t eqs, 
		const std::size_t dofs)
	{
		cv_dims[0] = inner_cells_amount.x + 2 * cv_ghost_cells;
		cv_dims[1] = inner_cells_amount.y + 2 * cv_ghost_cells;
		cv_dims[2] = eqs;

		w_dims[0] = inner_cells_amount.x + 2 * interfaces_ghost_cells;
		w_dims[1] = inner_cells_amount.y + 2 * interfaces_ghost_cells;
		w_dims[2] = dofs;
		w_dims[3] = dofs;
		w_dims[4] = eqs;

		q_dims[0] = inner_cells_amount.x + 2 * interfaces_ghost_cells;
		q_dims[1] = inner_cells_amount.y + 2 * interfaces_ghost_cells;
		q_dims[2] = dofs;
		q_dims[3] = dofs;
		q_dims[4] = dofs;
		q_dims[5] = eqs;

		w_x_dims[0] = inner_cells_amount.x;
		w_x_dims[1] = inner_cells_amount.y + 2 * cv_ghost_cells;
		w_x_dims[2] = dofs;
		w_x_dims[3] = eqs;

		f_hat_dims[0] = dofs;
		f_hat_dims[1] = dofs;
		f_hat_dims[2] = dofs;
		f_hat_dims[3] = eqs;

		s_hat_dims[0] = dofs;
		s_hat_dims[1] = dofs;
		s_hat_dims[2] = dofs;
		s_hat_dims[3] = eqs;

		kappa_mu_f_xi_dims[0] = dofs;
		kappa_mu_f_xi_dims[1] = dofs;
		kappa_mu_f_xi_dims[2] = dofs;
		kappa_mu_f_xi_dims[3] = eqs;

		kappa_mu_f_eta_dims[0] = dofs;
		kappa_mu_f_eta_dims[1] = dofs;
		kappa_mu_f_eta_dims[2] = dofs;
		kappa_mu_f_eta_dims[3] = eqs;

		mu_mult_s_dims[0] = dofs;
		mu_mult_s_dims[1] = dofs;
		mu_mult_s_dims[2] = dofs;
		mu_mult_s_dims[3] = eqs;

		q_prev_dims[0] = dofs; 
		q_prev_dims[1] = dofs;
		q_prev_dims[2] = dofs;
		q_prev_dims[3] = eqs;

		q_next_dims[0] = dofs; 
		q_next_dims[1] = dofs;
		q_next_dims[2] = dofs;
		q_next_dims[3] = eqs;

		q_init_dims[0] = dofs;
		q_init_dims[1] = dofs;
		q_init_dims[2] = dofs;
		q_init_dims[3] = eqs;

		mu_tilda_dims[0] = dofs; 
		mu_tilda_dims[1] = dofs;

		kappa_tilda_dims[0] = dofs;
		kappa_tilda_dims[1] = dofs;
	}

	constexpr static std::size_t CV_DIMS = 3;
	constexpr static std::size_t W_DIMS = 5;
	constexpr static std::size_t Q_DIMS = 6;
	constexpr static std::size_t W_X_DIMS = 4;
	constexpr static std::size_t F_HAT_DIMS = 4;
	constexpr static std::size_t S_HAT_DIMS = 4;
	constexpr static std::size_t KAPPA_MU_F_XI_DIMS = 4;
	constexpr static std::size_t KAPPA_MU_F_ETA_DIMS = 4;
	constexpr static std::size_t MU_MULT_S_DIMS = 4;
	constexpr static std::size_t Q_PREV_DIMS = 4;
	constexpr static std::size_t Q_NEXT_DIMS = 4;
	constexpr static std::size_t Q_INIT_DIMS = 4;
	constexpr static std::size_t MU_TILDA_DIMS = 2;
	constexpr static std::size_t KAPPA_TILDA_DIMS = 2;


	std::size_t cv_dims[CV_DIMS];
	std::size_t w_dims[W_DIMS];
	std::size_t q_dims[Q_DIMS];
	std::size_t w_x_dims[W_X_DIMS];
	std::size_t w_y_dims[W_X_DIMS];
	std::size_t f_hat_dims[F_HAT_DIMS];
	std::size_t s_hat_dims[S_HAT_DIMS];
	std::size_t kappa_mu_f_xi_dims[KAPPA_MU_F_XI_DIMS];
	std::size_t kappa_mu_f_eta_dims[KAPPA_MU_F_ETA_DIMS];
	std::size_t mu_mult_s_dims[MU_MULT_S_DIMS];
	std::size_t q_prev_dims[Q_PREV_DIMS];
	std::size_t q_next_dims[Q_NEXT_DIMS];
	std::size_t q_init_dims[Q_INIT_DIMS];
	std::size_t mu_tilda_dims[MU_TILDA_DIMS];
	std::size_t kappa_tilda_dims[KAPPA_TILDA_DIMS];

};

struct WENO_kernels_storage_t
{
public:
	WENO_kernels_storage_t()
	{}

	WENO_kernels_storage_t(const std::size_t dofs, const std::size_t eqs, const Cells_amount_t inner_cells_amount, const std::size_t cv_ghost_cells) 
		//:	R_mult_u_kernel{dofs, eqs, dofs, dofs, (inner_cells_amount.y + 2 * cv_ghost_cells) * eqs, eqs, 1.0, 0.0}
		//,	R_mult_w_x_kernel{dofs, dofs * eqs, dofs, dofs, dofs * eqs, dofs * eqs, 1.0, 0.0}
		:	R_mult_u_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = (inner_cells_amount.y + 2 * cv_ghost_cells) * eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		,	R_mult_w_x_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs * eqs,
					.ld_dim = dofs * eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs * eqs,
					.ld_dim = dofs * eqs
				},
				1.0,
                0.0
			}
		{}

	Mkl_jit_sample R_mult_u_kernel{};
	Mkl_jit_sample R_mult_w_x_kernel{};
};

struct LST_kernels_storage_t
{
	LST_kernels_storage_t()
	{}

	LST_kernels_storage_t(const std::size_t dofs, const std::size_t eqs) 
		//:	kappa_mult_f_xi_kernel{dofs, eqs, dofs, dofs, dofs * eqs, dofs * eqs, 1.0, 0.0}
		//,	kappa_mult_f_eta_kernel{dofs, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		//,	mu_mult_s_kernel{dofs, eqs, dofs, dofs, eqs, eqs, 1.0, 0.0}
		:	kappa_mult_f_xi_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = dofs * eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = dofs * eqs
				},
				1.0,
                0.0
			}
		,	kappa_mult_f_eta_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		,	mu_mult_s_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = dofs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		{}

	Mkl_jit_sample kappa_mult_f_xi_kernel{};
	Mkl_jit_sample kappa_mult_f_eta_kernel{};
	Mkl_jit_sample mu_mult_s_kernel{};
};

struct ADER_kernels_storage_t
{
	ADER_kernels_storage_t()
	{}

	ADER_kernels_storage_t(const std::size_t dofs, const std::size_t eqs) 
		//:	q_L_conv_psi_1_xi_kernel{1, eqs, dofs, dofs, dofs*eqs, eqs, 1.0, 0.0}
        //,   q_R_conv_psi_0_xi_kernel{1, eqs, dofs, dofs, dofs*eqs, eqs, 1.0, 0.0}
		:	q_L_conv_psi_1_xi_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = dofs * eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = eqs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		,	q_R_conv_psi_0_xi_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = dofs * eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = eqs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		,	q_L_conv_psi_1_eta_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = eqs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		,	q_R_conv_psi_0_eta_kernel{
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = dofs,
					.ld_dim = dofs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = dofs,
					.cols = eqs,
					.ld_dim = eqs
				},
				Mkl_jit_sample::blas_sizes_t{
					.rows = 1,
					.cols = eqs,
					.ld_dim = eqs
				},
				1.0,
                0.0
			}
		{}

	Mkl_jit_sample q_L_conv_psi_1_xi_kernel{};
    Mkl_jit_sample q_R_conv_psi_0_xi_kernel{};
    Mkl_jit_sample q_L_conv_psi_1_eta_kernel{};
    Mkl_jit_sample q_R_conv_psi_0_eta_kernel{};
};

class Parameters_t
{
public:
	Parameters_t(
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
			,	dims{inner_cells_amount, cv_ghost_cells, interfaces_ghost_cells, eqs, dofs}
			,	WENO_kernels{dofs, eqs, inner_cells_amount, cv_ghost_cells}
			,	LST_kernels{dofs, eqs}
			,	ADER_kernels{dofs, eqs}
	{}

	std::size_t degree;
	std::size_t dofs;
	std::size_t eqs;

	std::size_t cv_ghost_cells;
	std::size_t interfaces_ghost_cells;

	std::pair<floating_point_t, floating_point_t> limits_x;
	std::pair<floating_point_t, floating_point_t> limits_y;

	floating_point_t dx;
	floating_point_t dy;

	Cells_amount_t inner_cells_amount;
	Cells_amount_t interfaces_cells_amount;
	Shift_t shift;
	Matrices_t matrix;
	Dims_t dims;

	WENO_kernels_storage_t WENO_kernels;
	LST_kernels_storage_t LST_kernels;
	ADER_kernels_storage_t ADER_kernels;
};

#endif
