#ifndef CONFIG_H_INCLUDED
#define CONFIG_H_INCLUDED

///--------------------
#ifdef USE_MKL
#include "mkl.h"
#endif

#ifdef USE_BLAS
#include <cblas.h>
#endif

///--------------------
#ifdef USE_GCC
#define restrict __restrict__
#endif

///--------------------
#ifdef USE_DOUBLE
using floating_point_t = double;
#define FP_SCANF_FLAG "%lf"
#define FP_PRINTF_FLAG "%lf\t"
#endif

#ifdef USE_FLOAT
using floating_point_t = float;
#define FP_SCANF_FLAG "%f"
#define FP_PRINTF_FLAG "%f\t"
#endif

struct Primitive_variables_t
{
    floating_point_t rho;
    floating_point_t p;
    floating_point_t u_x;
    floating_point_t u_y;
    floating_point_t eps;
    floating_point_t e;
};

///--------------------
constexpr std::size_t get_dofs(const std::size_t degree) noexcept
{
	return degree + 1;
}

//constexpr std::size_t degree = 4;
//sconstexpr std::size_t dofs = get_dofs(degree);		
//constexpr std::size_t eqs = 3;	

//constexpr std::size_t inner_cells_amount = 10;
//constexpr std::size_t cv_ghost_cells = dofs;	
//constexpr std::size_t interfaces_amount = inner_cells_amount + 1;
//constexpr std::size_t interfaces_ghost_cells = 1;

constexpr double pi = 3.1415926535897932384626433832795028841971;
constexpr floating_point_t CFL_number = 0.4;
constexpr floating_point_t substance_gamma = 1.4;					
constexpr floating_point_t gamma_minus_one = substance_gamma - 1.0;
//constexpr floating_point_t dx = 1.0 / inner_cells_amount;
//constexpr std::pair<floating_point_t, floating_point_t> limits = {0.0, 1.0};


enum class Boundary_condition_t{periodic, free_outflow, rigit_wall};

#ifdef USE_IC_CONST
constexpr char test_name[256] = "Const_test";
constexpr floating_point_t t_end = 1.0;
constexpr Boundary_condition_t bc_left = Boundary_condition_t::periodic;
constexpr Boundary_condition_t bc_right = Boundary_condition_t::periodic;
constexpr Boundary_condition_t bc_top = Boundary_condition_t::periodic;
constexpr Boundary_condition_t bc_bot = Boundary_condition_t::periodic;
#endif
#ifdef USE_IC_SIN
constexpr char test_name[256] = "2D_Sin_test";
constexpr floating_point_t t_end = 1.0;
constexpr Boundary_condition_t bc_left = Boundary_condition_t::periodic;
constexpr Boundary_condition_t bc_right = Boundary_condition_t::periodic;
constexpr Boundary_condition_t bc_top = Boundary_condition_t::periodic;
constexpr Boundary_condition_t bc_bot = Boundary_condition_t::periodic;
#endif
#ifdef USE_IC_SOD
constexpr char test_name[256] = "Sod_test";
constexpr floating_point_t t_end = 0.15;
constexpr Boundary_condition_t bc_left = Boundary_condition_t::free_outflow;
constexpr Boundary_condition_t bc_right = Boundary_condition_t::free_outflow;
#endif
#ifdef USE_IC_LAX
constexpr char test_name[256] = "Lax_test";
constexpr floating_point_t t_end = 0.15;
constexpr Boundary_condition_t bc_left = Boundary_condition_t::free_outflow;
constexpr Boundary_condition_t bc_right = Boundary_condition_t::free_outflow;
#endif
#ifdef USE_IC_TSW
constexpr char test_name[256] = "Two_shock_waves_test";
constexpr floating_point_t t_end = 0.15;
constexpr Boundary_condition_t bc_left = Boundary_condition_t::free_outflow;
constexpr Boundary_condition_t bc_right = Boundary_condition_t::free_outflow;
#endif
#ifdef USE_IC_TRW
constexpr char test_name[256] = "Two_rarifaction_waves_test";
constexpr floating_point_t t_end = 0.15;
constexpr Boundary_condition_t bc_left = Boundary_condition_t::free_outflow;
constexpr Boundary_condition_t bc_right = Boundary_condition_t::free_outflow;
#endif


#endif