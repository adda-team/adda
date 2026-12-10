/* CUDA runtime, cuFFT, cuBLAS, and device kernel routines for ADDA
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
#endif

#include "cudacore.h"
// system/CUDA headers
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <cufft.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum {
	CUDA_ERR_RUNTIME = 0,
	CUDA_ERR_CUFFT   = 1,
	CUDA_ERR_CUBLAS  = 2
};

#define BLOCK_SIZE 256
#define MAX_RED_BLOCKS 1024
#define MAX_GRID_1D 67108864ULL

static cudaStream_t g_stream = NULL;
static cublasHandle_t g_cublas = NULL;
static cufftHandle g_fft_plan = 0;
static bool g_fft_valid = false;
static double *d_red_buf = NULL; // MAX_RED_BLOCKS * 3 doubles
static double *d_red_out = NULL; // 3 doubles

#define CU_CH_LOC(call,msg,file,line) do { \
	cudaError_t err_ = (call); \
	if (err_ != cudaSuccess) CudaReportError(CUDA_ERR_RUNTIME,(int)err_,(msg),(file),(line)); \
} while (0)

#define CU_CH(call) CU_CH_LOC((call),NULL,__FILE__,__LINE__)

#define CUFFT_CH_LOC(call,file,line) do { \
	cufftResult err_ = (call); \
	if (err_ != CUFFT_SUCCESS) CudaReportError(CUDA_ERR_CUFFT,(int)err_,NULL,(file),(line)); \
} while (0)

#define CUBLAS_CH_LOC(call,file,line) do { \
	cublasStatus_t err_ = (call); \
	if (err_ != CUBLAS_STATUS_SUCCESS) CudaReportError(CUDA_ERR_CUBLAS,(int)err_,NULL,(file),(line)); \
} while (0)

//======================================================================================================================
// Device complex arithmetic and warp/block reduction helpers

static __host__ __device__ __forceinline__ cuDoubleComplex c_add(const cuDoubleComplex a,const cuDoubleComplex b)
{
	return make_cuDoubleComplex(a.x + b.x,a.y + b.y);
}

static __host__ __device__ __forceinline__ cuDoubleComplex c_sub(const cuDoubleComplex a,const cuDoubleComplex b)
{
	return make_cuDoubleComplex(a.x - b.x,a.y - b.y);
}

static __host__ __device__ __forceinline__ cuDoubleComplex c_mul(const cuDoubleComplex a,const cuDoubleComplex b)
{
	return make_cuDoubleComplex(a.x*b.x - a.y*b.y,a.x*b.y + a.y*b.x);
}

static __host__ __device__ __forceinline__ cuDoubleComplex c_mul_conj_b(const cuDoubleComplex a,const cuDoubleComplex b)
// a * conj(b)
{
	return make_cuDoubleComplex(a.x*b.x + a.y*b.y,a.y*b.x - a.x*b.y);
}

static __host__ __device__ __forceinline__ cuDoubleComplex c_conj(const cuDoubleComplex a)
{
	return make_cuDoubleComplex(a.x,-a.y);
}

static __host__ __device__ __forceinline__ double c_abs2(const cuDoubleComplex a)
{
	return a.x*a.x + a.y*a.y;
}

static inline unsigned int grid_1d(const size_t n)
{
	const size_t blocks = (n + BLOCK_SIZE - 1) / BLOCK_SIZE;
	return (unsigned int)(blocks > MAX_GRID_1D ? MAX_GRID_1D : (blocks == 0 ? 1 : blocks));
}

static inline unsigned int red_blocks(const size_t n)
{
	const size_t blocks = (n + BLOCK_SIZE - 1) / BLOCK_SIZE;
	return (unsigned int)(blocks > MAX_RED_BLOCKS ? MAX_RED_BLOCKS : (blocks == 0 ? 1 : blocks));
}

static __device__ __forceinline__ double warp_reduce_sum(double val)
{
	for (int offset = 16; offset > 0; offset >>= 1) val += __shfl_down_sync(0xffffffffU,val,offset);
	return val;
}

static __device__ __forceinline__ double block_reduce_sum(double val)
{
	__shared__ double shared[BLOCK_SIZE / 32];
	const int lane = threadIdx.x & 31;
	const int wid = threadIdx.x >> 5;
	val = warp_reduce_sum(val);
	if (lane == 0) shared[wid] = val;
	__syncthreads();
	val = (threadIdx.x < (BLOCK_SIZE / 32)) ? shared[lane] : 0.0;
	if (wid == 0) val = warp_reduce_sum(val);
	return val;
}

__global__ static void k_reduce_final_1(const int nblocks,const double * __restrict__ in,double * __restrict__ out)
{
	double sum = 0.0;
	for (int i = threadIdx.x; i < nblocks; i += BLOCK_SIZE) sum += in[i];
	sum = block_reduce_sum(sum);
	if (threadIdx.x == 0) out[0] = sum;
}

__global__ static void k_reduce_final_2(const int nblocks,const double * __restrict__ in,double * __restrict__ out)
{
	double s0 = 0.0,s1 = 0.0;
	for (int i = threadIdx.x; i < nblocks; i += BLOCK_SIZE) {
		s0 += in[2*i];
		s1 += in[2*i + 1];
	}
	s0 = block_reduce_sum(s0);
	__syncthreads();
	s1 = block_reduce_sum(s1);
	if (threadIdx.x == 0) {
		out[0] = s0;
		out[1] = s1;
	}
}

__global__ static void k_reduce_final_3(const int nblocks,const double * __restrict__ in,double * __restrict__ out)
{
	double s0 = 0.0,s1 = 0.0,s2 = 0.0;
	for (int i = threadIdx.x; i < nblocks; i += BLOCK_SIZE) {
		s0 += in[3*i];
		s1 += in[3*i + 1];
		s2 += in[3*i + 2];
	}
	s0 = block_reduce_sum(s0);
	__syncthreads();
	s1 = block_reduce_sum(s1);
	__syncthreads();
	s2 = block_reduce_sum(s2);
	if (threadIdx.x == 0) {
		out[0] = s0;
		out[1] = s1;
		out[2] = s2;
	}
}

static double finish_reduce_1(const unsigned int nb,const char *srcfile,const int srcline)
{
	double res = 0.0;
	k_reduce_final_1<<<1,BLOCK_SIZE,0,g_stream>>>((int)nb,d_red_buf,d_red_out);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	CU_CH_LOC(cudaMemcpyAsync(&res,d_red_out,sizeof(double),cudaMemcpyDeviceToHost,g_stream),NULL,srcfile,srcline);
	CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
	return res;
}

//======================================================================================================================
// MatVec kernels (scatter, Fourier-space Green's tensor contraction, gather)

__global__ static void k_arith1(const size_t nvoid_Ndip,const size_t gridY,const size_t gridZ,const size_t G_tot,
	const unsigned char * __restrict__ material,const unsigned short * __restrict__ position,
	const cuDoubleComplex * __restrict__ cc_sqrt,const cuDoubleComplex * __restrict__ argvec,
	cuDoubleComplex * __restrict__ Xmatrix,cuDoubleComplex * __restrict__ XmatrixR,const int her)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t id = (size_t)blockIdx.x * blockDim.x + threadIdx.x; id < nvoid_Ndip; id += stride) {
		const size_t j = 3 * id;
		const unsigned char mat = material[id];
		const size_t ix = position[j];
		const size_t iy = position[j + 1];
		const size_t iz = position[j + 2];
		const size_t idx = (ix * gridY + iy) * gridZ + iz;
		size_t idxR = 0;
		if (XmatrixR != NULL) {
			const size_t izR = (iz == 0) ? 0 : (gridZ - iz);
			idxR = (ix * gridY + iy) * gridZ + izR;
		}
		#pragma unroll
		for (int c = 0; c < 3; c++) {
			cuDoubleComplex a = argvec[j + c];
			if (her) a.y = -a.y;
			const cuDoubleComplex val = c_mul(cc_sqrt[mat * 3 + c],a);
			Xmatrix[c * G_tot + idx] = val;
			if (XmatrixR != NULL) XmatrixR[c * G_tot + idxR] = val;
		}
	}
}

static __device__ __forceinline__ void dev_sym_matvec(const cuDoubleComplex fmat[6],const cuDoubleComplex xv[3],
	cuDoubleComplex yv[3])
{
	yv[0] = c_add(c_mul(fmat[0],xv[0]),c_add(c_mul(fmat[1],xv[1]),c_mul(fmat[2],xv[2])));
	yv[1] = c_add(c_mul(fmat[1],xv[0]),c_add(c_mul(fmat[3],xv[1]),c_mul(fmat[4],xv[2])));
	yv[2] = c_add(c_mul(fmat[2],xv[0]),c_add(c_mul(fmat[4],xv[1]),c_mul(fmat[5],xv[2])));
}

static __device__ __forceinline__ void dev_refl_matvec(const cuDoubleComplex fmat[6],const cuDoubleComplex xv[3],
	cuDoubleComplex yv[3])
// M21 = M12, M31 = -M13, M32 = -M23
{
	yv[0] = c_add(c_mul(fmat[0],xv[0]),c_add(c_mul(fmat[1],xv[1]),c_mul(fmat[2],xv[2])));
	yv[1] = c_add(c_mul(fmat[1],xv[0]),c_add(c_mul(fmat[3],xv[1]),c_mul(fmat[4],xv[2])));
	const cuDoubleComplex neg_20 = c_mul(fmat[2],xv[0]);
	const cuDoubleComplex neg_41 = c_mul(fmat[4],xv[1]);
	const cuDoubleComplex pos_52 = c_mul(fmat[5],xv[2]);
	yv[2] = make_cuDoubleComplex(pos_52.x - neg_20.x - neg_41.x,pos_52.y - neg_20.y - neg_41.y);
}

__global__ static void k_arith3(const size_t G_tot,const size_t gridX,const size_t gridY,const size_t gridZ,
	const size_t DsizeY,const size_t DsizeZ,const size_t RsizeY,const int reduced_fft,const int transposed,
	cuDoubleComplex * __restrict__ Xmatrix,const cuDoubleComplex * __restrict__ XmatrixR,
	const cuDoubleComplex * __restrict__ Dmatrix,const cuDoubleComplex * __restrict__ Rmatrix)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x; idx < G_tot; idx += stride) {
		const size_t z = idx % gridZ;
		const size_t tmp = idx / gridZ;
		const size_t y = tmp % gridY;
		const size_t x = tmp / gridY;

		cuDoubleComplex xv[3],yv[3],fmat[6];
		xv[0] = Xmatrix[idx];
		xv[1] = Xmatrix[G_tot + idx];
		xv[2] = Xmatrix[2 * G_tot + idx];

		size_t xa = x,ya = y,za = z;
		if (transposed) {
			if (xa > 0) xa = gridX - xa;
			if (ya > 0) ya = gridY - ya;
			if (za > 0) za = gridZ - za;
		}
		else {
			if (ya >= DsizeY) ya = gridY - ya;
			if (za >= DsizeZ) za = gridZ - za;
		}
		const size_t jD = 6 * ((xa * DsizeZ + za) * DsizeY + ya);
		#pragma unroll
		for (int f = 0; f < 6; f++) fmat[f] = Dmatrix[jD + f];

		if (reduced_fft) {
			if (y >= DsizeY) {
				fmat[1].x = -fmat[1].x; fmat[1].y = -fmat[1].y;
				if (z >= DsizeZ) {
					fmat[2].x = -fmat[2].x; fmat[2].y = -fmat[2].y;
				}
				else {
					fmat[4].x = -fmat[4].x; fmat[4].y = -fmat[4].y;
				}
			}
			else if (z >= DsizeZ) {
				fmat[2].x = -fmat[2].x; fmat[2].y = -fmat[2].y;
				fmat[4].x = -fmat[4].x; fmat[4].y = -fmat[4].y;
			}
		}
		dev_sym_matvec(fmat,xv,yv);

		if (XmatrixR != NULL) {
			cuDoubleComplex xvR[3],yvR[3],fmatR[6];
			xvR[0] = XmatrixR[idx];
			xvR[1] = XmatrixR[G_tot + idx];
			xvR[2] = XmatrixR[2 * G_tot + idx];

			size_t xaR = x,yaR = y;
			if (transposed) {
				if (xaR > 0) xaR = gridX - xaR;
				if (yaR > 0) yaR = gridY - yaR;
			}
			else if (yaR >= RsizeY) yaR = gridY - yaR;

			const size_t jR = 6 * ((xaR * gridZ + z) * RsizeY + yaR);
			#pragma unroll
			for (int f = 0; f < 6; f++) fmatR[f] = Rmatrix[jR + f];

			if (reduced_fft && y >= RsizeY) {
				fmatR[1].x = -fmatR[1].x; fmatR[1].y = -fmatR[1].y;
				fmatR[4].x = -fmatR[4].x; fmatR[4].y = -fmatR[4].y;
			}
			if (transposed) {
				fmatR[2].x = -fmatR[2].x; fmatR[2].y = -fmatR[2].y;
				fmatR[4].x = -fmatR[4].x; fmatR[4].y = -fmatR[4].y;
			}
			dev_refl_matvec(fmatR,xvR,yvR);
			yv[0] = c_add(yv[0],yvR[0]);
			yv[1] = c_add(yv[1],yvR[1]);
			yv[2] = c_add(yv[2],yvR[2]);
		}

		Xmatrix[idx]             = yv[0];
		Xmatrix[G_tot + idx]     = yv[1];
		Xmatrix[2 * G_tot + idx] = yv[2];
	}
}

__global__ static void k_arith5(const size_t nvoid_Ndip,const size_t gridY,const size_t gridZ,const size_t G_tot,
	const unsigned char * __restrict__ material,const unsigned short * __restrict__ position,
	const cuDoubleComplex * __restrict__ cc_sqrt,const cuDoubleComplex * __restrict__ argvec,
	const cuDoubleComplex * __restrict__ Xmatrix,cuDoubleComplex * __restrict__ resultvec,const int her)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t id = (size_t)blockIdx.x * blockDim.x + threadIdx.x; id < nvoid_Ndip; id += stride) {
		const size_t j = 3 * id;
		const unsigned char mat = material[id];
		const size_t idx = ((size_t)position[j] * gridY + position[j + 1]) * gridZ + position[j + 2];
		#pragma unroll
		for (int c = 0; c < 3; c++) {
			cuDoubleComplex prod = c_mul(cc_sqrt[mat * 3 + c],Xmatrix[c * G_tot + idx]);
			if (her) prod.y = -prod.y;
			resultvec[j + c] = c_add(argvec[j + c],prod);
		}
	}
}

__global__ static void k_arith5_ipr(const size_t nvoid_Ndip,const size_t gridY,const size_t gridZ,const size_t G_tot,
	const unsigned char * __restrict__ material,const unsigned short * __restrict__ position,
	const cuDoubleComplex * __restrict__ cc_sqrt,const cuDoubleComplex * __restrict__ argvec,
	const cuDoubleComplex * __restrict__ Xmatrix,cuDoubleComplex * __restrict__ resultvec,const int her,
	double * __restrict__ red_buf)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t id = (size_t)blockIdx.x * blockDim.x + threadIdx.x; id < nvoid_Ndip; id += stride) {
		const size_t j = 3 * id;
		const unsigned char mat = material[id];
		const size_t idx = ((size_t)position[j] * gridY + position[j + 1]) * gridZ + position[j + 2];
		#pragma unroll
		for (int c = 0; c < 3; c++) {
			cuDoubleComplex prod = c_mul(cc_sqrt[mat * 3 + c],Xmatrix[c * G_tot + idx]);
			if (her) prod.y = -prod.y;
			const cuDoubleComplex res = c_add(argvec[j + c],prod);
			resultvec[j + c] = res;
			sum += c_abs2(res);
		}
	}
	sum = block_reduce_sum(sum);
	if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
}

//======================================================================================================================
// Krylov linear algebra kernels

__global__ static void k_norm2(const size_t n,const cuDoubleComplex * __restrict__ a,double * __restrict__ red_buf)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) sum += c_abs2(a[i]);
	sum = block_reduce_sum(sum);
	if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
}

__global__ static void k_dot_conj_b(const size_t n,const cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,double * __restrict__ red_buf)
{
	double sr = 0.0,si = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex p = c_mul_conj_b(a[i],b[i]);
		sr += p.x;
		si += p.y;
	}
	sr = block_reduce_sum(sr);
	__syncthreads();
	si = block_reduce_sum(si);
	if (threadIdx.x == 0) {
		red_buf[2 * blockIdx.x]     = sr;
		red_buf[2 * blockIdx.x + 1] = si;
	}
}

__global__ static void k_dot_unconj(const size_t n,const cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,double * __restrict__ red_buf)
{
	double sr = 0.0,si = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex p = c_mul(a[i],b[i]);
		sr += p.x;
		si += p.y;
	}
	sr = block_reduce_sum(sr);
	__syncthreads();
	si = block_reduce_sum(si);
	if (threadIdx.x == 0) {
		red_buf[2 * blockIdx.x]     = sr;
		red_buf[2 * blockIdx.x + 1] = si;
	}
}

__global__ static void k_dot_self_conj_norm2(const size_t n,const cuDoubleComplex * __restrict__ a,
	double * __restrict__ red_buf)
{
	double b0 = 0.0,b1 = 0.0,b2 = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex v = a[i];
		b0 += v.x * v.x;
		b1 += v.y * v.y;
		b2 += v.x * v.y;
	}
	b0 = block_reduce_sum(b0);
	__syncthreads();
	b1 = block_reduce_sum(b1);
	__syncthreads();
	b2 = block_reduce_sum(b2);
	if (threadIdx.x == 0) {
		red_buf[3 * blockIdx.x]     = b0;
		red_buf[3 * blockIdx.x + 1] = b1;
		red_buf[3 * blockIdx.x + 2] = b2;
	}
}

__global__ static void k_increm110_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex * __restrict__ c,const cuDoubleComplex c1,
	const cuDoubleComplex c2)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = c_add(c_add(c_mul(c1,a[i]),c_mul(c2,b[i])),c[i]);
}

__global__ static void k_increm011_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex * __restrict__ c,const cuDoubleComplex c1,
	const cuDoubleComplex c2)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = c_add(a[i],c_add(c_mul(c1,b[i]),c_mul(c2,c[i])));
}

__global__ static void k_increm110_d_c_conj(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex * __restrict__ c,const double c1,
	const cuDoubleComplex c2,double * __restrict__ red_buf)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex ca = make_cuDoubleComplex(c1 * a[i].x,-c1 * a[i].y);
		const cuDoubleComplex cb = c_mul(c2,c_conj(b[i]));
		const cuDoubleComplex v = c_add(c_add(ca,cb),c[i]);
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_increm111_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex * __restrict__ c,const cuDoubleComplex c1,
	const cuDoubleComplex c2,const cuDoubleComplex c3)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = c_add(c_add(c_mul(c1,a[i]),c_mul(c2,b[i])),c_mul(c3,c[i]));
}

__global__ static void k_axpy_d(const size_t n,cuDoubleComplex * __restrict__ a,const cuDoubleComplex * __restrict__ b,
	const double c1,const double c2,double * __restrict__ red_buf)
// a = c1*a + c2*b (real c1, c2)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex v = make_cuDoubleComplex(c1 * a[i].x + c2 * b[i].x,c1 * a[i].y + c2 * b[i].y);
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_increm11_d_c(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const double c1,const cuDoubleComplex c2,double * __restrict__ red_buf)
// a = c1*a + c2*b (real c1, complex c2)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex cb = c_mul(c2,b[i]);
		const cuDoubleComplex v = make_cuDoubleComplex(c1 * a[i].x + cb.x,c1 * a[i].y + cb.y);
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_increm10_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex c,double * __restrict__ red_buf)
// a = c*a + b
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex v = c_add(c_mul(c,a[i]),b[i]);
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_lincomb_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex * __restrict__ c,const cuDoubleComplex c1,
	const cuDoubleComplex c2,double * __restrict__ red_buf)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex v = c_add(c_mul(c1,b[i]),c_mul(c2,c[i]));
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_lincomb1_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex * __restrict__ c,const cuDoubleComplex c1,
	const int conj_b,double * __restrict__ red_buf)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex bi = conj_b ? c_conj(b[i]) : b[i];
		const cuDoubleComplex v = c_add(c_mul(c1,bi),c[i]);
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_subtr(const size_t n,cuDoubleComplex * __restrict__ a,const cuDoubleComplex * __restrict__ b,
	const cuDoubleComplex * __restrict__ c,double * __restrict__ red_buf)
{
	double sum = 0.0;
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) {
		const cuDoubleComplex v = c_sub(b[i],c[i]);
		a[i] = v;
		if (red_buf != NULL) sum += c_abs2(v);
	}
	if (red_buf != NULL) {
		sum = block_reduce_sum(sum);
		if (threadIdx.x == 0) red_buf[blockIdx.x] = sum;
	}
}

__global__ static void k_mult(const size_t n,cuDoubleComplex * __restrict__ a,const cuDoubleComplex * __restrict__ b,
	const double c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = make_cuDoubleComplex(c * b[i].x,c * b[i].y);
}

__global__ static void k_mult_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const cuDoubleComplex c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = c_mul(c,b[i]);
}

__global__ static void k_mult_self(const size_t n,cuDoubleComplex * __restrict__ a,const double c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = make_cuDoubleComplex(c * a[i].x,c * a[i].y);
}

__global__ static void k_mult_self_conj(const size_t n,cuDoubleComplex * __restrict__ a,const double c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = make_cuDoubleComplex(c * a[i].x,-c * a[i].y);
}

__global__ static void k_mult_self_cmplx(const size_t n,cuDoubleComplex * __restrict__ a,const cuDoubleComplex c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride)
		a[i] = c_mul(c,a[i]);
}

__global__ static void k_mult_mat(const size_t nd,cuDoubleComplex * __restrict__ a,
	const cuDoubleComplex * __restrict__ b,const unsigned char * __restrict__ mat,
	const cuDoubleComplex * __restrict__ c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < nd; i += stride) {
		const size_t k = 3 * i;
		const cuDoubleComplex *val = c + 3 * (size_t)mat[i];
		a[k]     = c_mul(val[0],b[k]);
		a[k + 1] = c_mul(val[1],b[k + 1]);
		a[k + 2] = c_mul(val[2],b[k + 2]);
	}
}

__global__ static void k_mult_self_mat(const size_t nd,cuDoubleComplex * __restrict__ a,
	const unsigned char * __restrict__ mat,const cuDoubleComplex * __restrict__ c)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < nd; i += stride) {
		const size_t k = 3 * i;
		const cuDoubleComplex *val = c + 3 * (size_t)mat[i];
		a[k]     = c_mul(val[0],a[k]);
		a[k + 1] = c_mul(val[1],a[k + 1]);
		a[k + 2] = c_mul(val[2],a[k + 2]);
	}
}

__global__ static void k_conj(const size_t n,cuDoubleComplex * __restrict__ a)
{
	const size_t stride = (size_t)gridDim.x * blockDim.x;
	for (size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x; i < n; i += stride) a[i].y = -a[i].y;
}

//======================================================================================================================
// Exported C ABI functions

extern "C" void cuk_get_compile_versions(int *cudart_ver,int cufft_ver[3],int cublas_ver[3])
{
	*cudart_ver = CUDART_VERSION;
#ifdef CUFFT_VER_MAJOR
	cufft_ver[0] = CUFFT_VER_MAJOR;
	cufft_ver[1] = CUFFT_VER_MINOR;
	cufft_ver[2] = CUFFT_VER_PATCH;
#else
	cufft_ver[0] = CUFFT_VERSION / 1000;
	cufft_ver[1] = (CUFFT_VERSION % 1000) / 100;
	cufft_ver[2] = CUFFT_VERSION % 100;
#endif
	cublas_ver[0] = CUBLAS_VER_MAJOR;
	cublas_ver[1] = CUBLAS_VER_MINOR;
	cublas_ver[2] = CUBLAS_VER_PATCH;
}

extern "C" void cuk_init_device(const int gpu_ind,char *dev_name,const size_t name_len,int *cc_major,int *cc_minor,
	size_t *total_mem,size_t *free_mem,const char *srcfile,const int srcline)
{
	int dev_count = 0;
	const cudaError_t cerr = cudaGetDeviceCount(&dev_count);
	if (cerr == cudaErrorNoDevice || (cerr == cudaSuccess && dev_count == 0))
		CudaReportError(CUDA_ERR_RUNTIME,(int)cerr,"No CUDA-compatible GPU found",srcfile,srcline);
	CU_CH_LOC(cerr,NULL,srcfile,srcline);
	if (gpu_ind >= dev_count) {
		char msg[128];
		snprintf(msg,sizeof(msg),"The specified GPU index (%d) must be less than the total number of available GPUs (%d)",
			gpu_ind,dev_count);
		CudaReportError(CUDA_ERR_RUNTIME,(int)cudaErrorInvalidDevice,msg,srcfile,srcline);
	}
	CU_CH_LOC(cudaSetDevice(gpu_ind),NULL,srcfile,srcline);

	cudaDeviceProp prop;
	CU_CH_LOC(cudaGetDeviceProperties(&prop,gpu_ind),NULL,srcfile,srcline);
	strncpy(dev_name,prop.name,name_len - 1);
	dev_name[name_len - 1] = '\0';
	*cc_major = prop.major;
	*cc_minor = prop.minor;

	CU_CH_LOC(cudaMemGetInfo(free_mem,total_mem),NULL,srcfile,srcline);
	CU_CH_LOC(cudaStreamCreate(&g_stream),NULL,srcfile,srcline);
	CUBLAS_CH_LOC(cublasCreate(&g_cublas),srcfile,srcline);
	CUBLAS_CH_LOC(cublasSetStream(g_cublas,g_stream),srcfile,srcline);
	CU_CH_LOC(cudaMalloc((void **)&d_red_buf,MAX_RED_BLOCKS * 3 * sizeof(double)),"d_red_buf",srcfile,srcline);
	CU_CH_LOC(cudaMalloc((void **)&d_red_out,3 * sizeof(double)),"d_red_out",srcfile,srcline);
}

extern "C" void cuk_shutdown_device(const char *srcfile,const int srcline)
{
	if (d_red_buf != NULL) {
		CU_CH_LOC(cudaFree(d_red_buf),NULL,srcfile,srcline);
		d_red_buf = NULL;
	}
	if (d_red_out != NULL) {
		CU_CH_LOC(cudaFree(d_red_out),NULL,srcfile,srcline);
		d_red_out = NULL;
	}
	if (g_cublas != NULL) {
		CUBLAS_CH_LOC(cublasDestroy(g_cublas),srcfile,srcline);
		g_cublas = NULL;
	}
	if (g_stream != NULL) {
		CU_CH_LOC(cudaStreamDestroy(g_stream),NULL,srcfile,srcline);
		g_stream = NULL;
	}
}

extern "C" void cuk_sync(const char *srcfile,const int srcline)
{
	if (g_stream != NULL) CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
	else CU_CH_LOC(cudaDeviceSynchronize(),NULL,srcfile,srcline);
}

extern "C" void *cuk_malloc(const size_t bytes,const char *name,const char *srcfile,const int srcline)
{
	void *ptr = NULL;
	const cudaError_t err = cudaMalloc(&ptr,bytes);
	if (err != cudaSuccess) {
		char msg[160];
		snprintf(msg,sizeof(msg),"Failed to allocate CUDA object '%s' (%zu bytes)",name,bytes);
		CudaReportError(CUDA_ERR_RUNTIME,(int)err,msg,srcfile,srcline);
	}
	return ptr;
}

extern "C" void cuk_free(void *ptr,const char *srcfile,const int srcline)
{
	if (ptr != NULL) CU_CH_LOC(cudaFree(ptr),NULL,srcfile,srcline);
}

extern "C" void cuk_memcpy_h2d(void *dst,const void *src,const size_t bytes,const int async_copy,const char *srcfile,
	const int srcline)
{
	if (bytes == 0) return;
	CU_CH_LOC(cudaMemcpyAsync(dst,src,bytes,cudaMemcpyHostToDevice,g_stream),NULL,srcfile,srcline);
	if (!async_copy) CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
}

extern "C" void cuk_memcpy_d2h(void *dst,const void *src,const size_t bytes,const int async_copy,const char *srcfile,
	const int srcline)
{
	if (bytes == 0) return;
	CU_CH_LOC(cudaMemcpyAsync(dst,src,bytes,cudaMemcpyDeviceToHost,g_stream),NULL,srcfile,srcline);
	if (!async_copy) CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
}

extern "C" void cuk_memcpy_d2d(void *dst,const void *src,const size_t bytes,const char *srcfile,const int srcline)
{
	if (bytes == 0) return;
	CU_CH_LOC(cudaMemcpyAsync(dst,src,bytes,cudaMemcpyDeviceToDevice,g_stream),NULL,srcfile,srcline);
}

extern "C" void cuk_memset_zero(void *dst,const size_t bytes,const char *srcfile,const int srcline)
{
	if (bytes == 0) return;
	CU_CH_LOC(cudaMemsetAsync(dst,0,bytes,g_stream),NULL,srcfile,srcline);
}

extern "C" size_t cuk_fft_estimate_3d_batch3(const size_t gx,const size_t gy,const size_t gz,const char *srcfile,
	const int srcline)
{
	cufftHandle tmp_plan = 0;
	size_t work_size = 0;
	long long dims[3] = { (long long)gx,(long long)gy,(long long)gz };
	const long long gtot = (long long)(gx * gy * gz);
	CUFFT_CH_LOC(cufftCreate(&tmp_plan),srcfile,srcline);
	CUFFT_CH_LOC(cufftSetAutoAllocation(tmp_plan,0),srcfile,srcline);
	CUFFT_CH_LOC(cufftMakePlanMany64(tmp_plan,3,dims,dims,1,gtot,dims,1,gtot,CUFFT_Z2Z,3,&work_size),srcfile,srcline);
	CUFFT_CH_LOC(cufftDestroy(tmp_plan),srcfile,srcline);
	return work_size;
}

extern "C" size_t cuk_fft_plan_3d_batch3(const size_t gx,const size_t gy,const size_t gz,const char *srcfile,
	const int srcline)
{
	size_t work_size = 0;
	long long dims[3] = { (long long)gx,(long long)gy,(long long)gz };
	const long long gtot = (long long)(gx * gy * gz);
	CUFFT_CH_LOC(cufftCreate(&g_fft_plan),srcfile,srcline);
	CUFFT_CH_LOC(cufftSetStream(g_fft_plan,g_stream),srcfile,srcline);
	CUFFT_CH_LOC(cufftMakePlanMany64(g_fft_plan,3,dims,dims,1,gtot,dims,1,gtot,CUFFT_Z2Z,3,&work_size),srcfile,srcline);
	CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
	g_fft_valid = true;
	return work_size;
}

extern "C" void cuk_fft_destroy(const char *srcfile,const int srcline)
{
	if (g_fft_valid) {
		CUFFT_CH_LOC(cufftDestroy(g_fft_plan),srcfile,srcline);
		g_fft_plan = 0;
		g_fft_valid = false;
	}
}

extern "C" void cuk_matvec_exec(const size_t nvoid_Ndip,const size_t gx,const size_t gy,const size_t gz,
	const size_t dsizeY,const size_t dsizeZ,const size_t rsizeY,const int reduced_fft,const int transposed,
	const int her,const int calc_ipr,const void *d_mat,const void *d_pos,const void *d_cc,const void *d_D,
	const void *d_R,void *d_X,void *d_XR,const void *d_in,void *d_out,double *ipr_out,double *timings_pt,
	const char *srcfile,const int srcline)
{
	const size_t G_tot = gx * gy * gz;
	cuDoubleComplex *X = (cuDoubleComplex *)d_X;
	cuDoubleComplex *XR = (cuDoubleComplex *)d_XR;

	cudaEvent_t ev[7];
	if (timings_pt != NULL) {
		for (int i = 0; i < 7; i++) CU_CH_LOC(cudaEventCreate(&ev[i]),NULL,srcfile,srcline);
		CU_CH_LOC(cudaEventRecord(ev[0],g_stream),NULL,srcfile,srcline);
	}

	CU_CH_LOC(cudaMemsetAsync(X,0,3 * G_tot * sizeof(cuDoubleComplex),g_stream),NULL,srcfile,srcline);
	if (XR != NULL) CU_CH_LOC(cudaMemsetAsync(XR,0,3 * G_tot * sizeof(cuDoubleComplex),g_stream),NULL,srcfile,srcline);
	if (nvoid_Ndip > 0) {
		k_arith1<<<grid_1d(nvoid_Ndip),BLOCK_SIZE,0,g_stream>>>(nvoid_Ndip,gy,gz,G_tot,(const unsigned char *)d_mat,
			(const unsigned short *)d_pos,(const cuDoubleComplex *)d_cc,(const cuDoubleComplex *)d_in,X,XR,her);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	if (timings_pt != NULL) CU_CH_LOC(cudaEventRecord(ev[1],g_stream),NULL,srcfile,srcline);

	CUFFT_CH_LOC(cufftExecZ2Z(g_fft_plan,X,X,CUFFT_FORWARD),srcfile,srcline);
	if (XR != NULL) CUFFT_CH_LOC(cufftExecZ2Z(g_fft_plan,XR,XR,CUFFT_FORWARD),srcfile,srcline);
	if (timings_pt != NULL) CU_CH_LOC(cudaEventRecord(ev[2],g_stream),NULL,srcfile,srcline);

	k_arith3<<<grid_1d(G_tot),BLOCK_SIZE,0,g_stream>>>(G_tot,gx,gy,gz,dsizeY,dsizeZ,rsizeY,reduced_fft,transposed,X,XR,
		(const cuDoubleComplex *)d_D,(const cuDoubleComplex *)d_R);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	if (timings_pt != NULL) CU_CH_LOC(cudaEventRecord(ev[3],g_stream),NULL,srcfile,srcline);

	CUFFT_CH_LOC(cufftExecZ2Z(g_fft_plan,X,X,CUFFT_INVERSE),srcfile,srcline);
	if (timings_pt != NULL) CU_CH_LOC(cudaEventRecord(ev[4],g_stream),NULL,srcfile,srcline);

	if (calc_ipr) {
		if (nvoid_Ndip == 0) *ipr_out = 0.0;
		else {
			const unsigned int nb = red_blocks(nvoid_Ndip);
			k_arith5_ipr<<<nb,BLOCK_SIZE,0,g_stream>>>(nvoid_Ndip,gy,gz,G_tot,(const unsigned char *)d_mat,
				(const unsigned short *)d_pos,(const cuDoubleComplex *)d_cc,(const cuDoubleComplex *)d_in,X,
				(cuDoubleComplex *)d_out,her,d_red_buf);
			CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
			if (timings_pt != NULL) CU_CH_LOC(cudaEventRecord(ev[5],g_stream),NULL,srcfile,srcline);
			*ipr_out = finish_reduce_1(nb,srcfile,srcline);
		}
	}
	else {
		if (nvoid_Ndip > 0) {
			k_arith5<<<grid_1d(nvoid_Ndip),BLOCK_SIZE,0,g_stream>>>(nvoid_Ndip,gy,gz,G_tot,(const unsigned char *)d_mat,
				(const unsigned short *)d_pos,(const cuDoubleComplex *)d_cc,(const cuDoubleComplex *)d_in,X,
				(cuDoubleComplex *)d_out,her);
			CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		}
		if (timings_pt != NULL) CU_CH_LOC(cudaEventRecord(ev[5],g_stream),NULL,srcfile,srcline);
	}

	if (timings_pt != NULL) {
		CU_CH_LOC(cudaEventRecord(ev[6],g_stream),NULL,srcfile,srcline);
		CU_CH_LOC(cudaEventSynchronize(ev[6]),NULL,srcfile,srcline);
		float ms = 0.0f;
		for (int i = 0; i < 6; i++) {
			CU_CH_LOC(cudaEventElapsedTime(&ms,ev[i],ev[i + 1]),NULL,srcfile,srcline);
			timings_pt[i] = 1e-3 * (double)ms;
		}
		CU_CH_LOC(cudaEventElapsedTime(&ms,ev[0],ev[6]),NULL,srcfile,srcline);
		timings_pt[6] = 1e-3 * (double)ms;
		for (int i = 0; i < 7; i++) CU_CH_LOC(cudaEventDestroy(ev[i]),NULL,srcfile,srcline);
	}
	else if (!calc_ipr) CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
}

//======================================================================================================================
// Exported GPU linear algebra wrappers

extern "C" double cuk_norm2(const size_t n,const void *d_a,const char *srcfile,const int srcline)
{
	if (n == 0) return 0.0;
	if (n <= (size_t)INT_MAX) {
		cuDoubleComplex res;
		CUBLAS_CH_LOC(cublasZdotc(g_cublas,(int)n,(const cuDoubleComplex *)d_a,1,(const cuDoubleComplex *)d_a,1,&res),
			srcfile,srcline);
		return res.x;
	}
	const unsigned int nb = red_blocks(n);
	k_norm2<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(const cuDoubleComplex *)d_a,d_red_buf);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	return finish_reduce_1(nb,srcfile,srcline);
}

extern "C" void cuk_dot_prod(const size_t n,const void *d_a,const void *d_b,double *re,double *im,const char *srcfile,
	const int srcline)
// ADDA convention: sum(a[i] * conj(b[i])) = cublasZdotc(b, a)
{
	if (n == 0) {
		*re = 0.0;
		*im = 0.0;
		return;
	}
	if (n <= (size_t)INT_MAX) {
		cuDoubleComplex res;
		CUBLAS_CH_LOC(cublasZdotc(g_cublas,(int)n,(const cuDoubleComplex *)d_b,1,(const cuDoubleComplex *)d_a,1,&res),
			srcfile,srcline);
		*re = res.x;
		*im = res.y;
		return;
	}
	const unsigned int nb = red_blocks(n);
	double out[2];
	k_dot_conj_b<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(const cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,d_red_buf);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	k_reduce_final_2<<<1,BLOCK_SIZE,0,g_stream>>>((int)nb,d_red_buf,d_red_out);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	CU_CH_LOC(cudaMemcpyAsync(out,d_red_out,2 * sizeof(double),cudaMemcpyDeviceToHost,g_stream),NULL,srcfile,srcline);
	CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
	*re = out[0];
	*im = out[1];
}

extern "C" void cuk_dot_prod_conj(const size_t n,const void *d_a,const void *d_b,double *re,double *im,
	const char *srcfile,const int srcline)
// ADDA convention: sum(a[i] * b[i]) = cublasZdotu(a, b)
{
	if (n == 0) {
		*re = 0.0;
		*im = 0.0;
		return;
	}
	if (n <= (size_t)INT_MAX) {
		cuDoubleComplex res;
		CUBLAS_CH_LOC(cublasZdotu(g_cublas,(int)n,(const cuDoubleComplex *)d_a,1,(const cuDoubleComplex *)d_b,1,&res),
			srcfile,srcline);
		*re = res.x;
		*im = res.y;
		return;
	}
	const unsigned int nb = red_blocks(n);
	double out[2];
	k_dot_unconj<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(const cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,d_red_buf);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	k_reduce_final_2<<<1,BLOCK_SIZE,0,g_stream>>>((int)nb,d_red_buf,d_red_out);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	CU_CH_LOC(cudaMemcpyAsync(out,d_red_out,2 * sizeof(double),cudaMemcpyDeviceToHost,g_stream),NULL,srcfile,srcline);
	CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
	*re = out[0];
	*im = out[1];
}

extern "C" void cuk_dot_self_conj_norm2(const size_t n,const void *d_a,double *re,double *im,double *norm2,
	const char *srcfile,const int srcline)
{
	if (n == 0) {
		*re = 0.0;
		*im = 0.0;
		*norm2 = 0.0;
		return;
	}
	const unsigned int nb = red_blocks(n);
	double buf[3];
	k_dot_self_conj_norm2<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(const cuDoubleComplex *)d_a,d_red_buf);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	k_reduce_final_3<<<1,BLOCK_SIZE,0,g_stream>>>((int)nb,d_red_buf,d_red_out);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	CU_CH_LOC(cudaMemcpyAsync(buf,d_red_out,3 * sizeof(double),cudaMemcpyDeviceToHost,g_stream),NULL,srcfile,srcline);
	CU_CH_LOC(cudaStreamSynchronize(g_stream),NULL,srcfile,srcline);
	*norm2 = buf[0] + buf[1];
	*re = buf[0] - buf[1];
	*im = 2.0 * buf[2];
}

extern "C" void cuk_increm110_cmplx(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1r,
	const double c1i,const double c2r,const double c2i)
{
	if (n == 0) return;
	k_increm110_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
		(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),make_cuDoubleComplex(c2r,c2i));
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_increm011_cmplx(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1r,
	const double c1i,const double c2r,const double c2i)
{
	if (n == 0) return;
	k_increm011_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
		(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),make_cuDoubleComplex(c2r,c2i));
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_increm110_d_c_conj(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1,
	const double c2r,const double c2i,double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_increm110_d_c_conj<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,
			(const cuDoubleComplex *)d_b,(const cuDoubleComplex *)d_c,c1,make_cuDoubleComplex(c2r,c2i),NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_increm110_d_c_conj<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,c1,make_cuDoubleComplex(c2r,c2i),d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_increm111_cmplx(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1r,
	const double c1i,const double c2r,const double c2i,const double c3r,const double c3i)
{
	if (n == 0) return;
	k_increm111_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
		(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),make_cuDoubleComplex(c2r,c2i),
		make_cuDoubleComplex(c3r,c3i));
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_increm(const size_t n,void *d_a,const void *d_b,double *inprod,const char *srcfile,
	const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL && n <= (size_t)INT_MAX) {
		const cuDoubleComplex one = make_cuDoubleComplex(1.0,0.0);
		CUBLAS_CH_LOC(cublasZaxpy(g_cublas,(int)n,&one,(const cuDoubleComplex *)d_b,1,(cuDoubleComplex *)d_a,1),srcfile,
			srcline);
		return;
	}
	if (inprod == NULL) {
		k_axpy_d<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,1.0,
			NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_axpy_d<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,1.0,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_decrem(const size_t n,void *d_a,const void *d_b,double *inprod,const char *srcfile,
	const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL && n <= (size_t)INT_MAX) {
		const cuDoubleComplex neg_one = make_cuDoubleComplex(-1.0,0.0);
		CUBLAS_CH_LOC(cublasZaxpy(g_cublas,(int)n,&neg_one,(const cuDoubleComplex *)d_b,1,(cuDoubleComplex *)d_a,1),
			srcfile,srcline);
		return;
	}
	if (inprod == NULL) {
		k_axpy_d<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,-1.0,
			NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_axpy_d<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,-1.0,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_increm01(const size_t n,void *d_a,const void *d_b,const double c,double *inprod,const char *srcfile,
	const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL && n <= (size_t)INT_MAX) {
		const cuDoubleComplex alpha = make_cuDoubleComplex(c,0.0);
		CUBLAS_CH_LOC(cublasZaxpy(g_cublas,(int)n,&alpha,(const cuDoubleComplex *)d_b,1,(cuDoubleComplex *)d_a,1),
			srcfile,srcline);
		return;
	}
	if (inprod == NULL) {
		k_axpy_d<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,c,NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_axpy_d<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,c,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_increm10(const size_t n,void *d_a,const void *d_b,const double c,double *inprod,const char *srcfile,
	const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_axpy_d<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,c,1.0,NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_axpy_d<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,c,1.0,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_increm11_d_c(const size_t n,void *d_a,const void *d_b,const double c1,const double c2r,
	const double c2i,double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_increm11_d_c<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,c1,
			make_cuDoubleComplex(c2r,c2i),NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_increm11_d_c<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,c1,
			make_cuDoubleComplex(c2r,c2i),d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_increm01_cmplx(const size_t n,void *d_a,const void *d_b,const double cr,const double ci,
	double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL && n <= (size_t)INT_MAX) {
		const cuDoubleComplex alpha = make_cuDoubleComplex(cr,ci);
		CUBLAS_CH_LOC(cublasZaxpy(g_cublas,(int)n,&alpha,(const cuDoubleComplex *)d_b,1,(cuDoubleComplex *)d_a,1),
			srcfile,srcline);
		return;
	}
	if (inprod == NULL) {
		k_increm11_d_c<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,
			make_cuDoubleComplex(cr,ci),NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_increm11_d_c<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,1.0,
			make_cuDoubleComplex(cr,ci),d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_increm10_cmplx(const size_t n,void *d_a,const void *d_b,const double cr,const double ci,
	double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_increm10_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			make_cuDoubleComplex(cr,ci),NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_increm10_cmplx<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			make_cuDoubleComplex(cr,ci),d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_lincomb_cmplx(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1r,
	const double c1i,const double c2r,const double c2i,double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_lincomb_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),make_cuDoubleComplex(c2r,c2i),NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_lincomb_cmplx<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),make_cuDoubleComplex(c2r,c2i),d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_lincomb1_cmplx(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1r,
	const double c1i,double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_lincomb1_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),0,NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_lincomb1_cmplx<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),0,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_lincomb1_cmplx_conj(const size_t n,void *d_a,const void *d_b,const void *d_c,const double c1r,
	const double c1i,double *inprod,const char *srcfile,const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_lincomb1_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),1,NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_lincomb1_cmplx<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,make_cuDoubleComplex(c1r,c1i),1,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_subtr(const size_t n,void *d_a,const void *d_b,const void *d_c,double *inprod,const char *srcfile,
	const int srcline)
{
	if (n == 0) {
		if (inprod != NULL) *inprod = 0.0;
		return;
	}
	if (inprod == NULL) {
		k_subtr<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,NULL);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
	}
	else {
		const unsigned int nb = red_blocks(n);
		k_subtr<<<nb,BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
			(const cuDoubleComplex *)d_c,d_red_buf);
		CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
		*inprod = finish_reduce_1(nb,srcfile,srcline);
	}
}

extern "C" void cuk_mult(const size_t n,void *d_a,const void *d_b,const double c)
{
	if (n == 0) return;
	k_mult<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,c);
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_mult_cmplx(const size_t n,void *d_a,const void *d_b,const double cr,const double ci)
{
	if (n == 0) return;
	k_mult_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
		make_cuDoubleComplex(cr,ci));
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_mult_self(const size_t n,void *d_a,const double c,const char *srcfile,const int srcline)
{
	if (n == 0) return;
	if (n <= (size_t)INT_MAX) {
		CUBLAS_CH_LOC(cublasZdscal(g_cublas,(int)n,&c,(cuDoubleComplex *)d_a,1),srcfile,srcline);
		return;
	}
	k_mult_self<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,c);
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
}

extern "C" void cuk_mult_self_conj(const size_t n,void *d_a,const double c)
{
	if (n == 0) return;
	k_mult_self_conj<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,c);
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_mult_self_cmplx(const size_t n,void *d_a,const double cr,const double ci,const char *srcfile,
	const int srcline)
{
	if (n == 0) return;
	if (n <= (size_t)INT_MAX) {
		const cuDoubleComplex alpha = make_cuDoubleComplex(cr,ci);
		CUBLAS_CH_LOC(cublasZscal(g_cublas,(int)n,&alpha,(cuDoubleComplex *)d_a,1),srcfile,srcline);
		return;
	}
	k_mult_self_cmplx<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a,make_cuDoubleComplex(cr,ci));
	CU_CH_LOC(cudaGetLastError(),NULL,srcfile,srcline);
}

extern "C" void cuk_mult_mat(const size_t nd,void *d_a,const void *d_b,const void *d_mat,const void *d_c)
{
	if (nd == 0) return;
	k_mult_mat<<<grid_1d(nd),BLOCK_SIZE,0,g_stream>>>(nd,(cuDoubleComplex *)d_a,(const cuDoubleComplex *)d_b,
		(const unsigned char *)d_mat,(const cuDoubleComplex *)d_c);
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_mult_self_mat(const size_t nd,void *d_a,const void *d_mat,const void *d_c)
{
	if (nd == 0) return;
	k_mult_self_mat<<<grid_1d(nd),BLOCK_SIZE,0,g_stream>>>(nd,(cuDoubleComplex *)d_a,(const unsigned char *)d_mat,
		(const cuDoubleComplex *)d_c);
	CU_CH(cudaGetLastError());
}

extern "C" void cuk_conj(const size_t n,void *d_a)
{
	if (n == 0) return;
	k_conj<<<grid_1d(n),BLOCK_SIZE,0,g_stream>>>(n,(cuDoubleComplex *)d_a);
	CU_CH(cudaGetLastError());
}
