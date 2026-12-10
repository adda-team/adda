/* All common CUDA variables and functions; void in non-CUDA mode
 *
 * Copyright (C) ADDA contributors
 * This file is part of ADDA.
 *
 * ADDA is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
 *
 * ADDA is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with ADDA. If not, see
 * <http://www.gnu.org/licenses/>.
 */
#ifdef ADDA_CUDA

#ifndef __cudacore_h
#define __cudacore_h

#include <stddef.h>

#ifndef __cplusplus
// project headers
#include "function.h"
#include "io.h"
#include "types.h"
// system headers
#include <stdbool.h>

// global CUDA variables
extern size_t cudaMem,cudaMemPeak,cudaMemMaxObj;
extern size_t cudaMemDev;
extern int gpuInd;
extern bool cuda_vec_on_gpu;

// lifecycle and setup routines (implemented in cudacore.c)
void cudainit(void);
void cudaunload(void);
void CudaPrintVersion(void);
void CudaInitBuffers(size_t Dsize,size_t Rsize);
void CudaUploadDmatrix(const doublecomplex * restrict Dmatrix,size_t Dsize);
void CudaUploadRmatrix(const doublecomplex * restrict Rmatrix,size_t Rsize);
void CudaInitFFT(void);
void CudaFreeFFT(void);
void CudaUpdateCC(void);

// Krylov solver vector residency routines (implemented in cudacore.c)
void CudaAllocSolverVecs(void);
void CudaFreeSolverVecs(void);
void CudaSolverBegin(void);
void CudaSolverEnd(void);
void CudaUploadVec(const doublecomplex * restrict hvec);
void CudaUploadCheckpointVecs(int vec_N);
void CudaDownloadCheckpointVecs(int vec_N);
void *CudaGetDevVec(const doublecomplex *hvec);

// internal buffers shared between cudacore.c, cudamatvec.c, and cudalinalg.c
extern void *d_Xmatrix,*d_XmatrixR,*d_Dmatrix,*d_Rmatrix;
extern void *d_material,*d_position,*d_cc_sqrt,*d_mat_tmp;
extern void *d_argvec,*d_resultvec;
extern size_t cuda_G_tot;
#endif // !__cplusplus

#ifdef __cplusplus
extern "C" {
#endif

// error reporting callback implemented in cudacore.c
void CudaReportError(int kind,int err,const char *msg,const char *srcfile,int srcline);

// low-level CUDA runtime, cuFFT, cuBLAS, and kernel wrappers (implemented in cudakernels.cu)
void cuk_get_compile_versions(int *cudart_ver,int cufft_ver[3],int cublas_ver[3]);
void cuk_init_device(int gpu_ind,char *dev_name,size_t name_len,int *cc_major,int *cc_minor,size_t *total_mem,
	size_t *free_mem,const char *srcfile,int srcline);
void cuk_shutdown_device(const char *srcfile,int srcline);
void cuk_sync(const char *srcfile,int srcline);

void *cuk_malloc(size_t bytes,const char *name,const char *srcfile,int srcline);
void cuk_free(void *ptr,const char *srcfile,int srcline);
void cuk_memcpy_h2d(void *dst,const void *src,size_t bytes,int async_copy,const char *srcfile,int srcline);
void cuk_memcpy_d2h(void *dst,const void *src,size_t bytes,int async_copy,const char *srcfile,int srcline);
void cuk_memcpy_d2d(void *dst,const void *src,size_t bytes,const char *srcfile,int srcline);
void cuk_memset_zero(void *dst,size_t bytes,const char *srcfile,int srcline);

size_t cuk_fft_estimate_3d_batch3(size_t gx,size_t gy,size_t gz,const char *srcfile,int srcline);
size_t cuk_fft_plan_3d_batch3(size_t gx,size_t gy,size_t gz,const char *srcfile,int srcline);
void cuk_fft_destroy(const char *srcfile,int srcline);

void cuk_matvec_exec(size_t nvoid_Ndip,size_t gx,size_t gy,size_t gz,size_t dsizeY,size_t dsizeZ,size_t rsizeY,
	int reduced_fft,int transposed,int her,int calc_ipr,const void *d_mat,const void *d_pos,const void *d_cc,
	const void *d_D,const void *d_R,void *d_X,void *d_XR,const void *d_in,void *d_out,double *ipr_out,
	double *timings_pt,const char *srcfile,int srcline);

// GPU linear algebra kernels & cuBLAS wrappers (implemented in cudakernels.cu)
double cuk_norm2(size_t n,const void *d_a,const char *srcfile,int srcline);
void cuk_dot_prod(size_t n,const void *d_a,const void *d_b,double *re,double *im,const char *srcfile,int srcline);
void cuk_dot_prod_conj(size_t n,const void *d_a,const void *d_b,double *re,double *im,const char *srcfile,int srcline);
void cuk_dot_self_conj_norm2(size_t n,const void *d_a,double *re,double *im,double *norm2,const char *srcfile,
	int srcline);

void cuk_increm110_cmplx(size_t n,void *d_a,const void *d_b,const void *d_c,double c1r,double c1i,double c2r,double c2i);
void cuk_increm011_cmplx(size_t n,void *d_a,const void *d_b,const void *d_c,double c1r,double c1i,double c2r,double c2i);
void cuk_increm110_d_c_conj(size_t n,void *d_a,const void *d_b,const void *d_c,double c1,double c2r,double c2i,
	double *inprod,const char *srcfile,int srcline);
void cuk_increm111_cmplx(size_t n,void *d_a,const void *d_b,const void *d_c,double c1r,double c1i,double c2r,double c2i,
	double c3r,double c3i);
void cuk_increm(size_t n,void *d_a,const void *d_b,double *inprod,const char *srcfile,int srcline);
void cuk_decrem(size_t n,void *d_a,const void *d_b,double *inprod,const char *srcfile,int srcline);
void cuk_increm01(size_t n,void *d_a,const void *d_b,double c,double *inprod,const char *srcfile,int srcline);
void cuk_increm10(size_t n,void *d_a,const void *d_b,double c,double *inprod,const char *srcfile,int srcline);
void cuk_increm11_d_c(size_t n,void *d_a,const void *d_b,double c1,double c2r,double c2i,double *inprod,
	const char *srcfile,int srcline);
void cuk_increm01_cmplx(size_t n,void *d_a,const void *d_b,double cr,double ci,double *inprod,const char *srcfile,
	int srcline);
void cuk_increm10_cmplx(size_t n,void *d_a,const void *d_b,double cr,double ci,double *inprod,const char *srcfile,
	int srcline);
void cuk_lincomb_cmplx(size_t n,void *d_a,const void *d_b,const void *d_c,double c1r,double c1i,double c2r,double c2i,
	double *inprod,const char *srcfile,int srcline);
void cuk_lincomb1_cmplx(size_t n,void *d_a,const void *d_b,const void *d_c,double c1r,double c1i,double *inprod,
	const char *srcfile,int srcline);
void cuk_lincomb1_cmplx_conj(size_t n,void *d_a,const void *d_b,const void *d_c,double c1r,double c1i,double *inprod,
	const char *srcfile,int srcline);
void cuk_subtr(size_t n,void *d_a,const void *d_b,const void *d_c,double *inprod,const char *srcfile,int srcline);
void cuk_mult(size_t n,void *d_a,const void *d_b,double c);
void cuk_mult_cmplx(size_t n,void *d_a,const void *d_b,double cr,double ci);
void cuk_mult_self(size_t n,void *d_a,double c,const char *srcfile,int srcline);
void cuk_mult_self_conj(size_t n,void *d_a,double c);
void cuk_mult_self_cmplx(size_t n,void *d_a,double cr,double ci,const char *srcfile,int srcline);
void cuk_mult_mat(size_t nd,void *d_a,const void *d_b,const void *d_mat,const void *d_c);
void cuk_mult_self_mat(size_t nd,void *d_a,const void *d_mat,const void *d_c);
void cuk_conj(size_t n,void *d_a);

#ifdef __cplusplus
}
#endif

#endif // __cudacore_h

#endif // ADDA_CUDA
