#ifndef MKL_JIT_SAMPLE_H_INCLUDED
#define MKL_JIT_SAMPLE_H_INCLUDED

#include <cstdio>
#include <cstdlib>



class Mkl_jit_sample
{
public:

	struct blas_sizes_t{
		std::size_t rows;
		std::size_t cols;
		std::size_t ld_dim;
	};	

	Mkl_jit_sample() = default;

	Mkl_jit_sample(
		blas_sizes_t A,
		blas_sizes_t B,
		blas_sizes_t C,
		const floating_point_t alpha = 1.0, 
		const floating_point_t beta = 0.0,
		const bool trans_a = false,
		const bool trans_b = false)
		:	m{A.rows}
		,	n{B.cols}
		,	k{A.cols}
		,	lda{A.ld_dim}
		,	ldb{B.ld_dim}
		,	ldc{C.ld_dim}
		,	alpha{alpha}
		, 	beta{beta}
		,   trans_a{trans_a}
		,	trans_b{trans_b}
	{
		assert(lda >= k);
		assert(ldb >= n);
		assert(ldc >= n);
		#ifdef USE_MKL
			mkl_jit_status_t creation_status = 
				#ifdef USE_DOUBLE
				mkl_jit_create_dgemm
				#endif
				#ifdef USE_FLOAT
				mkl_jit_create_sgemm
				#endif
				(
					&jitter,
					MKL_ROW_MAJOR,
					MKL_NOTRANS,
					MKL_NOTRANS,
					static_cast<MKL_INT>(m),
					static_cast<MKL_INT>(n),
					static_cast<MKL_INT>(k),
					alpha,
					static_cast<MKL_INT>(lda),
					static_cast<MKL_INT>(ldb),
					beta,
					static_cast<MKL_INT>(ldc)
				);

			if (creation_status != MKL_JIT_SUCCESS) 
			{
				std::printf("bad creation_status\n");
				exit(-1);
			}

			kernel = mkl_jit_get_dgemm_ptr(jitter);

			if (kernel == nullptr) 
			{
				std::printf("bad kernel\n");
				exit(-1);
			}
		#endif
	}

	Mkl_jit_sample(
		const std::size_t m, const std::size_t n, const std::size_t k, 
		const std::size_t lda, const std::size_t ldb, const std::size_t ldc, 
		const floating_point_t alpha = 1.0, const floating_point_t beta = 0.0)
		:	m{m}, n{n}, k{k}, lda{lda}, ldb{ldb}, ldc{ldc}, alpha{alpha}, beta{beta}
	{
		assert(lda >= k);
		assert(ldb >= n);
		assert(ldc >= n);
		#ifdef USE_MKL
			mkl_jit_status_t creation_status = 
				#ifdef USE_DOUBLE
				mkl_jit_create_dgemm
				#endif
				#ifdef USE_FLOAT
				mkl_jit_create_sgemm
				#endif
				(
					&jitter,
					MKL_ROW_MAJOR,
					MKL_NOTRANS,
					MKL_NOTRANS,
					static_cast<MKL_INT>(m),
					static_cast<MKL_INT>(n),
					static_cast<MKL_INT>(k),
					alpha,
					static_cast<MKL_INT>(lda),
					static_cast<MKL_INT>(ldb),
					beta,
					static_cast<MKL_INT>(ldc)
				);

			if (creation_status != MKL_JIT_SUCCESS) 
			{
				std::printf("bad creation_status\n");
				exit(-1);
			}

			kernel = mkl_jit_get_dgemm_ptr(jitter);

			if (kernel == nullptr) 
			{
				std::printf("bad kernel\n");
				exit(-1);
			}
		#endif
	}

	~Mkl_jit_sample()
	{
		#ifdef USE_MKL
			mkl_jit_status_t destruction_status = mkl_jit_destroy(jitter);

			if (destruction_status != MKL_JIT_SUCCESS) 
			{
				std::printf("bad destruction_status\n");
				exit(-1);
			}
		#endif
	}

	void gemm(const floating_point_t* const restrict a_ptr, const floating_point_t* const restrict b_ptr, floating_point_t* const restrict c_ptr) const
	{
		assert(a_ptr != nullptr);
		assert(b_ptr != nullptr);
		assert(c_ptr != nullptr);
		floating_point_t* const a_ptr_to_gemm = const_cast<floating_point_t*>(a_ptr);
		floating_point_t* const b_ptr_to_gemm = const_cast<floating_point_t*>(b_ptr);

		#ifdef USE_MKL
			kernel(jitter, a_ptr_to_gemm, b_ptr_to_gemm, c_ptr);
		#endif
		#ifdef USE_BLAS	
			#ifdef USE_DOUBLE
			cblas_dgemm
			#endif
			#ifdef USE_FLOAT
			cblas_sgemm
			#endif
				(CblasRowMajor, trans_a ? CblasTrans : CblasNoTrans, trans_b ? CblasTrans : CblasNoTrans, m, n, k, alpha, a_ptr_to_gemm, lda, b_ptr_to_gemm, ldb, beta, c_ptr, ldc);
		#endif
		#ifdef USE_SIMPLE_IMPL_NOOPT
			for (std::size_t i = 0; i < m; ++i) {
				for (std::size_t j = 0; j < n; ++j) {
					c_ptr[i * ldc + j] = beta * c_ptr[i * ldc + j];
					for (std::size_t t = 0; t < k; ++t) {
						c_ptr[i * ldc + j] += alpha * (a_ptr[i * lda + t] * b_ptr[t * ldb + j]);
					}
				}
			}
		#endif
		#ifdef USE_SIMPLE_IMPL_OPT
			for (std::size_t i = 0; i < m; ++i) {
				for (std::size_t j = 0; j < n; ++j) {
					c_ptr[i * ldc + j] = beta * c_ptr[i * ldc + j];
				}
			}
			for (std::size_t i = 0; i < m; ++i) {
				for (std::size_t t = 0; t < k; ++t) {
					for (std::size_t j = 0; j < n; ++j) {
						c_ptr[i * ldc + j] += alpha * a_ptr[i * lda + t] * b_ptr[t * ldb + j];
					}
				}
			}
		#endif
	}

private:
	#ifdef USE_MKL
		void* jitter = nullptr;
		dgemm_jit_kernel_t kernel = nullptr; 
	#endif

	[[maybe_unused]] std::size_t m;
	[[maybe_unused]] std::size_t n;
	[[maybe_unused]] std::size_t k;

	[[maybe_unused]] std::size_t lda;
	[[maybe_unused]] std::size_t ldb;
	[[maybe_unused]] std::size_t ldc;

	[[maybe_unused]] floating_point_t alpha = 0.0;
	[[maybe_unused]] floating_point_t beta = 0.0;

	[[maybe_unused]] bool trans_a = false;
	[[maybe_unused]] bool trans_b = false;
};


#endif