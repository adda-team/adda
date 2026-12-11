/* Core parts of the CUDA code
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
#ifndef ADDA_CUDA
#	error "This file requires ADDA_CUDA to be defined"
#	define ADDA_CUDA
#endif

#include "const.h" // keep this first
#include "cudacore.h" // corresponding header
// project headers
#include "comm.h"
#include "debug.h"
#include "io.h"
#include "memory.h"
#include "prec_time.h"
#include "vars.h"
// system headers
#include <stdio.h>
#include <stdlib.h>

// SEMI-GLOBAL VARIABLES

// defined and initialized in calculator.c
extern doublecomplex *rvec;
extern doublecomplex * restrict vec1,* restrict vec2,* restrict vec3,* restrict vec4,* restrict Avecbuffer;

// GLOBAL VARIABLES

size_t cudaMem,cudaMemPeak,cudaMemMaxObj;
size_t cudaMemDev;
int gpuInd;
bool cuda_vec_on_gpu = false;

void *d_Xmatrix = NULL,*d_XmatrixR = NULL,*d_Dmatrix = NULL,*d_Rmatrix = NULL;
void *d_material = NULL,*d_position = NULL,*d_cc_sqrt = NULL,*d_mat_tmp = NULL;
void *d_argvec = NULL,*d_resultvec = NULL;
size_t cuda_G_tot = 0;

// LOCAL VARIABLES

typedef struct {
	doublecomplex *host_ptr;
	void *dev_ptr;
	size_t bytes;
} cuda_vec_slot;

#define MAX_SOLVER_VECS 9
static cuda_vec_slot solver_vecs[MAX_SOLVER_VECS];
static int num_solver_vecs = 0;

static size_t sz_Xmatrix = 0,sz_XmatrixR = 0,sz_Dmatrix = 0,sz_Rmatrix = 0;
static size_t sz_material = 0,sz_position = 0,sz_cc_sqrt = 0,sz_mat_tmp = 0;
static size_t sz_argvec = 0,sz_resultvec = 0,sz_cufft_work = 0;

//======================================================================================================================

void CudaReportError(const int kind,const int err,const char *msg,const char *srcfile,const int srcline)
// Reports fatal CUDA runtime, cuFFT, or cuBLAS error through ADDA's standard error handler
{
	const char *subsys = (kind == 1) ? "cuFFT" : ((kind == 2) ? "cuBLAS" : "CUDA");
	if (msg == NULL) LogError(ALL,srcfile,srcline,"%s error code %d",subsys,err);
	else LogError(ALL,srcfile,srcline,"%s (%s error code %d)",msg,subsys,err);
}

//======================================================================================================================

static void *my_cudaMalloc(const size_t size,ERR_LOC_DECL,const char *name)
// Allocates device memory and updates CUDA memory statistics (respecting prognosis mode)
{
	void *ptr = NULL;
	(void)who;
	cudaMem += size;
	MAXIMIZE(cudaMemPeak,cudaMem);
	MAXIMIZE(cudaMemMaxObj,size);
	if (!prognosis && size > 0) ptr = cuk_malloc(size,name,srcfile,srcline);
	return ptr;
}

//======================================================================================================================

static void my_cudaFree(void **ptr,size_t *tracked_size,ERR_LOC_DECL)
// Releases device memory and decrements tracked CUDA memory count
{
	if (*tracked_size > 0) {
		if (cudaMem < *tracked_size) LogWarning(EC_WARN,ERR_LOC_CALL,"Inconsistency detected in handling CUDA memory: "
			"remaining memory (%zu) is smaller than size of the object to be freed (%zu)",cudaMem,*tracked_size);
		else cudaMem -= *tracked_size;
		*tracked_size = 0;
	}
	if (*ptr != NULL) {
		cuk_free(*ptr,srcfile,srcline);
		*ptr = NULL;
	}
}

#define CREATE_CU_BUFFER(buf,sz_var,bytes) do { \
	(sz_var) = (bytes); \
	(buf) = my_cudaMalloc((sz_var),ALL_POS,#buf); \
} while (0)

#define FREE_CU_BUFFER(buf,sz_var) my_cudaFree(&(buf),&(sz_var),ALL_POS)

//======================================================================================================================

void CudaPrintVersion(void)
// Prints CUDA runtime, cuFFT, and cuBLAS compile-time versions for 'adda_cuda -V'
{
	int cudart_v = 0,cufft_v[3] = {0,0,0},cublas_v[3] = {0,0,0};
	cuk_get_compile_versions(&cudart_v,cufft_v,cublas_v);
	printf("GPU-accelerated version conforming to CUDA %d.%d\n",cudart_v / 1000,(cudart_v % 1000) / 10);
	printf("Linked to cuFFT version %d.%d.%d\n",cufft_v[0],cufft_v[1],cufft_v[2]);
	printf("Linked to cuBLAS version %d.%d.%d\n",cublas_v[0],cublas_v[1],cublas_v[2]);
}

//======================================================================================================================

void cudainit(void)
// Initializes CUDA device, stream, and cuBLAS context
{
	char dev_name[256];
	int cc_major = 0,cc_minor = 0;
	size_t free_mem = 0;

	D("Starting CUDA init");
	PRINTFB("Searching for CUDA devices\n");
	cudaMem = cudaMemPeak = cudaMemMaxObj = 0;
	cuk_init_device(gpuInd,dev_name,sizeof(dev_name),&cc_major,&cc_minor,&cudaMemDev,&free_mem,POSIT);
	if (cc_major == 1 && cc_minor < 3) LogError(ALL_POS,"Double precision is not supported by CUDA device");
	PrintBoth(logfile,"Using CUDA device %s (compute capability %d.%d)\n",dev_name,cc_major,cc_minor);
	PrintBoth(logfile,"Device memory: total - %.0f MB\n",cudaMemDev / MBYTE);
	D("Available CUDA memory at startup: %.0f MB",free_mem / MBYTE);
	D("CUDA init complete");
}

//======================================================================================================================

void CudaInitBuffers(const size_t Dsize,const size_t Rsize)
// Allocates device buffers for FFT-based MatVec (or estimates memory in prognosis mode)
{
	cuda_G_tot = MultOverflow(gridX,gridYZ,ONE_POS_FUNC);
	const size_t xbuf_elems = MultOverflow(3,cuda_G_tot,ONE_POS_FUNC);
	const size_t xbuf_bytes = MultOverflow(xbuf_elems,sizeof(doublecomplex),ONE_POS_FUNC);

	CREATE_CU_BUFFER(d_Xmatrix,sz_Xmatrix,xbuf_bytes);
	if (surface) CREATE_CU_BUFFER(d_XmatrixR,sz_XmatrixR,xbuf_bytes);
	CREATE_CU_BUFFER(d_argvec,sz_argvec,local_nRows * sizeof(doublecomplex));
	CREATE_CU_BUFFER(d_resultvec,sz_resultvec,local_nRows * sizeof(doublecomplex));
	CREATE_CU_BUFFER(d_cc_sqrt,sz_cc_sqrt,sizeof(cc_sqrt));
	CREATE_CU_BUFFER(d_mat_tmp,sz_mat_tmp,sizeof(cc_sqrt));
	CREATE_CU_BUFFER(d_Dmatrix,sz_Dmatrix,Dsize * sizeof(doublecomplex));
	if (surface) CREATE_CU_BUFFER(d_Rmatrix,sz_Rmatrix,Rsize * sizeof(doublecomplex));
	CREATE_CU_BUFFER(d_material,sz_material,local_nvoid_Ndip * sizeof(*material));
	CREATE_CU_BUFFER(d_position,sz_position,local_nRows * sizeof(*position));

	if (prognosis) {
		sz_cufft_work = cuk_fft_estimate_3d_batch3(gridX,gridY,gridZ,POSIT);
		cudaMem += sz_cufft_work;
		MAXIMIZE(cudaMemPeak,cudaMem);
	}
	else {
		cuk_memcpy_h2d(d_material,material,sz_material,0,POSIT);
		cuk_memcpy_h2d(d_position,position,sz_position,0,POSIT);
	}
}

//======================================================================================================================

void CudaUploadDmatrix(const doublecomplex * restrict Dmatrix_h,const size_t Dsize)
// Copies Fourier-transformed Green's tensor Dmatrix to GPU
{
	cuk_memcpy_h2d(d_Dmatrix,Dmatrix_h,Dsize * sizeof(doublecomplex),0,POSIT);
}

//======================================================================================================================

void CudaUploadRmatrix(const doublecomplex * restrict Rmatrix_h,const size_t Rsize)
// Copies Fourier-transformed reflected Green's tensor Rmatrix to GPU
{
	cuk_memcpy_h2d(d_Rmatrix,Rmatrix_h,Rsize * sizeof(doublecomplex),0,POSIT);
}

//======================================================================================================================

void CudaInitFFT(void)
// Creates 3-component batched 3D cuFFT plan after Dmatrix initialization
{
#ifdef PRECISE_TIMING
	SYSTEM_TIME tvp[2];
#endif
	if (IFROOT) PRINTFB("Initializing cuFFT\n");
#ifdef PRECISE_TIMING
	GET_SYSTEM_TIME(tvp);
#endif
	sz_cufft_work = cuk_fft_plan_3d_batch3(gridX,gridY,gridZ,POSIT);
	if (sz_cufft_work != 0) {
		D("cuFFT work area size "FFORMM" MB\n",sz_cufft_work / MBYTE);
	}
	cudaMem += sz_cufft_work;
	MAXIMIZE(cudaMemPeak,cudaMem);
#ifdef PRECISE_TIMING
	GET_SYSTEM_TIME(tvp + 1);
	if (IFROOT) PrintBoth(logfile,
		"~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
		"         cuFFT planning       \n"
		"~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
		"Total = "FFORMPT"\n\n",
		DiffSystemTime(tvp,tvp + 1));
#endif
}

//======================================================================================================================

void CudaFreeFFT(void)
// Frees cuFFT plan and all MatVec device buffers
{
	cuk_sync(POSIT);
	cuk_fft_destroy(POSIT);
	if (sz_cufft_work > 0) {
		if (cudaMem >= sz_cufft_work) cudaMem -= sz_cufft_work;
		sz_cufft_work = 0;
	}
	FREE_CU_BUFFER(d_Xmatrix,sz_Xmatrix);
	if (surface) FREE_CU_BUFFER(d_XmatrixR,sz_XmatrixR);
	FREE_CU_BUFFER(d_argvec,sz_argvec);
	FREE_CU_BUFFER(d_resultvec,sz_resultvec);
	FREE_CU_BUFFER(d_cc_sqrt,sz_cc_sqrt);
	FREE_CU_BUFFER(d_mat_tmp,sz_mat_tmp);
	FREE_CU_BUFFER(d_Dmatrix,sz_Dmatrix);
	if (surface) FREE_CU_BUFFER(d_Rmatrix,sz_Rmatrix);
	FREE_CU_BUFFER(d_material,sz_material);
	FREE_CU_BUFFER(d_position,sz_position);
}

//======================================================================================================================

void CudaUpdateCC(void)
// Uploads updated coupling constants cc_sqrt to device memory
{
	cuk_memcpy_h2d(d_cc_sqrt,cc_sqrt,sizeof(cc_sqrt),0,POSIT);
}

//======================================================================================================================

static void register_solver_vec(doublecomplex *hptr,const char *name)
{
	const size_t bytes = local_nRows * sizeof(doublecomplex);
	if (num_solver_vecs >= MAX_SOLVER_VECS) LogError(ONE_POS,"Exceeded maximum number of CUDA solver vectors");
	solver_vecs[num_solver_vecs].host_ptr = hptr;
	solver_vecs[num_solver_vecs].bytes    = bytes;
	solver_vecs[num_solver_vecs].dev_ptr  = my_cudaMalloc(bytes,ALL_POS,name);
	num_solver_vecs++;
}

//======================================================================================================================

void CudaAllocSolverVecs(void)
// Allocates persistent GPU-resident Krylov vectors matching AllocateEverything()
{
	num_solver_vecs = 0;
	register_solver_vec(xvec,"d_xvec");
	register_solver_vec(rvec,"d_rvec");
	register_solver_vec(pvec,"d_pvec");
	register_solver_vec(Einc,"d_Einc");
	register_solver_vec(Avecbuffer,"d_Avecbuffer");

	switch (IterMethod) {
		case IT_BCGS2:
			register_solver_vec(vec1,"d_vec1");
			register_solver_vec(vec2,"d_vec2");
			register_solver_vec(vec3,"d_vec3");
			register_solver_vec(vec4,"d_vec4");
			break;
		case IT_CGNR:
		case IT_BICG_CS:
			break;
		case IT_BICGSTAB:
		case IT_QMR_CS:
			register_solver_vec(vec1,"d_vec1");
			register_solver_vec(vec2,"d_vec2");
			register_solver_vec(vec3,"d_vec3");
			break;
		case IT_CSYM:
		case IT_QMR_CS_2:
			register_solver_vec(vec1,"d_vec1");
			register_solver_vec(vec2,"d_vec2");
			break;
	}
}

//======================================================================================================================

void CudaFreeSolverVecs(void)
// Frees GPU-resident Krylov solver vectors
{
	int i;
	cuda_vec_on_gpu = false;
	for (i = 0; i < num_solver_vecs; i++) {
		my_cudaFree(&solver_vecs[i].dev_ptr,&solver_vecs[i].bytes,ALL_POS);
		solver_vecs[i].host_ptr = NULL;
	}
	num_solver_vecs = 0;
}

//======================================================================================================================

void *CudaGetDevVec(const doublecomplex *hvec)
// Maps host vector pointer to its GPU-resident counterpart (supports pointer swapping in iterative.c)
{
	int i;
	for (i = 0; i < num_solver_vecs; i++) {
		if (solver_vecs[i].host_ptr == hvec) return solver_vecs[i].dev_ptr;
	}
	LogError(ALL_POS,"Unregistered host vector pointer passed to CUDA solver");
}

//======================================================================================================================

void CudaUploadVec(const doublecomplex * restrict hvec)
// Uploads a single registered host vector to its GPU counterpart
{
	void *dptr = CudaGetDevVec(hvec);
	cuk_memcpy_h2d(dptr,hvec,local_nRows * sizeof(doublecomplex),0,POSIT);
}

//======================================================================================================================

void CudaSolverBegin(void)
// Enters GPU-resident Krylov mode at the start of IterativeSolver()
{
	CudaUploadVec(Einc);
	cuda_vec_on_gpu = true;
}

//======================================================================================================================

void CudaSolverEnd(void)
// Downloads converged dipole polarizations (pvec) and internal vector (xvec) to host at the end of IterativeSolver()
{
	const size_t bytes = local_nRows * sizeof(doublecomplex);
	cuk_memcpy_d2h(pvec,CudaGetDevVec(pvec),bytes,1,POSIT);
	cuk_memcpy_d2h(xvec,CudaGetDevVec(xvec),bytes,0,POSIT);
	cuda_vec_on_gpu = false;
}

//======================================================================================================================

void CudaUploadCheckpointVecs(const int vec_N)
// Uploads checkpointed vectors (xvec, rvec, pvec, and solver-specific vectors) to GPU after LoadIterChpoint()
{
	int i;
	CudaUploadVec(xvec);
	CudaUploadVec(rvec);
	CudaUploadVec(pvec);
	for (i = 0; i < vec_N; i++) {
		const int slot = 5 + i;
		if (slot < num_solver_vecs)
			cuk_memcpy_h2d(solver_vecs[slot].dev_ptr,solver_vecs[slot].host_ptr,solver_vecs[slot].bytes,0,POSIT);
	}
}

//======================================================================================================================

void CudaDownloadCheckpointVecs(const int vec_N)
// Downloads active GPU vectors to host before SaveIterChpoint() writes them to disk
{
	int i;
	const size_t bytes = local_nRows * sizeof(doublecomplex);
	cuk_memcpy_d2h(xvec,CudaGetDevVec(xvec),bytes,1,POSIT);
	cuk_memcpy_d2h(rvec,CudaGetDevVec(rvec),bytes,1,POSIT);
	cuk_memcpy_d2h(pvec,CudaGetDevVec(pvec),bytes,1,POSIT);
	for (i = 0; i < vec_N; i++) {
		const int slot = 5 + i;
		if (slot < num_solver_vecs)
			cuk_memcpy_d2h(solver_vecs[slot].host_ptr,solver_vecs[slot].dev_ptr,solver_vecs[slot].bytes,1,POSIT);
	}
	cuk_sync(POSIT);
}

//======================================================================================================================

void cudaunload(void)
// Releases CUDA context resources and checks for any leaked device allocations
{
	D("cudaunload started");
	cuk_sync(POSIT);
	if (cudaMem > 0) LogWarning(EC_WARN,ALL_POS,"Possible leak of CUDA memory (size %zu bytes) detected",cudaMem);
	cuk_shutdown_device(POSIT);
	D("cudaunload finished");
}
