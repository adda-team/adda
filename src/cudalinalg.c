/* GPU-accelerated linear algebra operations for iterative solvers in CUDA mode.
 * Falls back to host execution when invoked outside GPU-resident solver context (e.g. StoreIntFields).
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
#include "linalg.h" // corresponding header
// project headers
#include "cmplx.h"
#include "comm.h"
#include "cudacore.h"
#include "function.h"
#include "types.h"
#include "vars.h"
// system headers
#include <string.h>

//======================================================================================================================

void nInit(doublecomplex * restrict a)
{
	if (cuda_vec_on_gpu) cuk_memset_zero(CudaGetDevVec(a),local_nRows * sizeof(doublecomplex),POSIT);
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = 0;
	}
}

//======================================================================================================================

void nCopy(doublecomplex * restrict a,const doublecomplex * restrict b)
{
	if (cuda_vec_on_gpu) cuk_memcpy_d2d(CudaGetDevVec(a),CudaGetDevVec(b),local_nRows * sizeof(doublecomplex),POSIT);
	else memcpy(a,b,local_nRows * sizeof(doublecomplex));
}

//======================================================================================================================

double nNorm2(const doublecomplex * restrict a,TIME_TYPE *comm_timing)
{
	double sum = 0;
	if (cuda_vec_on_gpu) sum = cuk_norm2(local_nRows,CudaGetDevVec(a),POSIT);
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) sum += cAbs2(a[i]);
	}
	MyInnerProduct(&sum,double_type,1,comm_timing);
	return sum;
}

//======================================================================================================================

doublecomplex nDotProd(const doublecomplex * restrict a,const doublecomplex * restrict b,TIME_TYPE *comm_timing)
{
	doublecomplex sum = 0;
	if (cuda_vec_on_gpu) {
		double re = 0,im = 0;
		cuk_dot_prod(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),&re,&im,POSIT);
		sum = re + I * im;
	}
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) sum += a[i] * conj(b[i]);
	}
	MyInnerProduct(&sum,cmplx_type,1,comm_timing);
	return sum;
}

//======================================================================================================================

doublecomplex nDotProd_conj(const doublecomplex * restrict a,const doublecomplex * restrict b,TIME_TYPE *comm_timing)
{
	doublecomplex sum = 0;
	if (cuda_vec_on_gpu) {
		double re = 0,im = 0;
		cuk_dot_prod_conj(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),&re,&im,POSIT);
		sum = re + I * im;
	}
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) sum += a[i] * b[i];
	}
	MyInnerProduct(&sum,cmplx_type,1,comm_timing);
	return sum;
}

//======================================================================================================================

doublecomplex nDotProdSelf_conj(const doublecomplex * restrict a,TIME_TYPE *comm_timing)
{
	doublecomplex sum = 0;
	if (cuda_vec_on_gpu) {
		const void *da = CudaGetDevVec(a);
		double re = 0,im = 0;
		cuk_dot_prod_conj(local_nRows,da,da,&re,&im,POSIT);
		sum = re + I * im;
	}
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) sum += a[i] * a[i];
	}
	MyInnerProduct(&sum,cmplx_type,1,comm_timing);
	return sum;
}

//======================================================================================================================

doublecomplex nDotProdSelf_conj_Norm2(const doublecomplex * restrict a,double * restrict norm,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		double re = 0,im = 0,n2 = 0;
		cuk_dot_self_conj_norm2(local_nRows,CudaGetDevVec(a),&re,&im,&n2,POSIT);
		double buf[3] = { 0.5 * (n2 + re),0.5 * (n2 - re),0.5 * im };
		MyInnerProduct(buf,double_type,3,comm_timing);
		*norm = buf[0] + buf[1];
		return (buf[0] - buf[1]) + I * (2.0 * buf[2]);
	}
	else {
		size_t i;
		double buf[3] = { 0,0,0 };
		for (i = 0; i < local_nRows; i++) {
			buf[0] += creal(a[i]) * creal(a[i]);
			buf[1] += cimag(a[i]) * cimag(a[i]);
			buf[2] += creal(a[i]) * cimag(a[i]);
		}
		MyInnerProduct(buf,double_type,3,comm_timing);
		*norm = buf[0] + buf[1];
		return buf[0] - buf[1] + I * 2 * buf[2];
	}
}

//======================================================================================================================

void nIncrem110_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const doublecomplex c1,const doublecomplex c2)
{
	if (cuda_vec_on_gpu)
		cuk_increm110_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),creal(c1),cimag(c1),
			creal(c2),cimag(c2));
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = c1 * a[i] + c2 * b[i] + c[i];
	}
}

//======================================================================================================================

void nIncrem011_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const doublecomplex c1,const doublecomplex c2)
{
	if (cuda_vec_on_gpu)
		cuk_increm011_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),creal(c1),cimag(c1),
			creal(c2),cimag(c2));
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] += c1 * b[i] + c2 * c[i];
	}
}

//======================================================================================================================

void nIncrem110_d_c_conj(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const double c1,const doublecomplex c2,double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm110_d_c_conj(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),c1,creal(c2),cimag(c2),
			inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c1 * conj(a[i]) + c2 * conj(b[i]) + c[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nIncrem111_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const doublecomplex c1,const doublecomplex c2,const doublecomplex c3)
{
	if (cuda_vec_on_gpu)
		cuk_increm111_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),creal(c1),cimag(c1),
			creal(c2),cimag(c2),creal(c3),cimag(c3));
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = c1 * a[i] + c2 * b[i] + c3 * c[i];
	}
}

//======================================================================================================================

void nIncrem(doublecomplex * restrict a,const doublecomplex * restrict b,double * restrict inprod,
	TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] += b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nDecrem(doublecomplex * restrict a,const doublecomplex * restrict b,double * restrict inprod,
	TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_decrem(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] -= b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nIncrem01(doublecomplex * restrict a,const doublecomplex * restrict b,const double c,double * restrict inprod,
	TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm01(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),c,inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] += c * b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nIncrem10(doublecomplex * restrict a,const doublecomplex * restrict b,const double c,double * restrict inprod,
	TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm10(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),c,inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c * a[i] + b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nIncrem11_d_c(doublecomplex * restrict a,const doublecomplex * restrict b,const double c1,const doublecomplex c2,
	double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm11_d_c(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),c1,creal(c2),cimag(c2),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c1 * a[i] + c2 * b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nIncrem01_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex c,
	double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm01_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),creal(c),cimag(c),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] += c * b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nIncrem10_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex c,
	double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_increm10_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),creal(c),cimag(c),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c * a[i] + b[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nLinComb_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const doublecomplex c1,const doublecomplex c2,double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_lincomb_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),creal(c1),cimag(c1),
			creal(c2),cimag(c2),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c1 * b[i] + c2 * c[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nLinComb1_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const doublecomplex c1,double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_lincomb1_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),creal(c1),cimag(c1),inprod,
			POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c1 * b[i] + c[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nLinComb1_cmplx_conj(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	const doublecomplex c1,double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_lincomb1_cmplx_conj(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),creal(c1),cimag(c1),
			inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = c1 * conj(b[i]) + c[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nSubtr(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex * restrict c,
	double * restrict inprod,TIME_TYPE *comm_timing)
{
	if (cuda_vec_on_gpu) {
		cuk_subtr(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),CudaGetDevVec(c),inprod,POSIT);
		if (inprod != NULL) MyInnerProduct(inprod,double_type,1,comm_timing);
	}
	else {
		size_t i;
		double sum = 0;
		for (i = 0; i < local_nRows; i++) {
			a[i] = b[i] - c[i];
			if (inprod != NULL) sum += cAbs2(a[i]);
		}
		if (inprod != NULL) {
			*inprod = sum;
			MyInnerProduct(inprod,double_type,1,comm_timing);
		}
	}
}

//======================================================================================================================

void nMult(doublecomplex * restrict a,const doublecomplex * restrict b,const double c)
{
	if (cuda_vec_on_gpu) cuk_mult(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),c);
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = c * b[i];
	}
}

//======================================================================================================================

void nMult_cmplx(doublecomplex * restrict a,const doublecomplex * restrict b,const doublecomplex c)
{
	if (cuda_vec_on_gpu) cuk_mult_cmplx(local_nRows,CudaGetDevVec(a),CudaGetDevVec(b),creal(c),cimag(c));
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = c * b[i];
	}
}

//======================================================================================================================

void nMultSelf(doublecomplex * restrict a,const double c)
{
	if (cuda_vec_on_gpu) cuk_mult_self(local_nRows,CudaGetDevVec(a),c,POSIT);
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] *= c;
	}
}

//======================================================================================================================

void nMultSelf_conj(doublecomplex * restrict a,const double c)
{
	if (cuda_vec_on_gpu) cuk_mult_self_conj(local_nRows,CudaGetDevVec(a),c);
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = c * conj(a[i]);
	}
}

//======================================================================================================================

void nMultSelf_cmplx(doublecomplex * restrict a,const doublecomplex c)
{
	if (cuda_vec_on_gpu) cuk_mult_self_cmplx(local_nRows,CudaGetDevVec(a),creal(c),cimag(c),POSIT);
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] *= c;
	}
}

//======================================================================================================================

void nMult_mat(doublecomplex * restrict a,const doublecomplex * restrict b,/*const*/ doublecomplex (* restrict c)[3])
{
	if (cuda_vec_on_gpu) {
		const void *dc;
		if ((const void *)c == (const void *)cc_sqrt) dc = d_cc_sqrt;
		else {
			cuk_memcpy_h2d(d_mat_tmp,c,(size_t)Nmat * 3 * sizeof(doublecomplex),1,POSIT);
			dc = d_mat_tmp;
		}
		cuk_mult_mat(local_nvoid_Ndip,CudaGetDevVec(a),CudaGetDevVec(b),d_material,dc);
	}
	else {
		size_t i,k;
		const doublecomplex * restrict val;
		for (i = 0,k = 0; i < local_nvoid_Ndip; i++,k += 3) {
			val = c[material[i]];
			a[k]     = val[0] * b[k];
			a[k + 1] = val[1] * b[k + 1];
			a[k + 2] = val[2] * b[k + 2];
		}
	}
}

//======================================================================================================================

void nMultSelf_mat(doublecomplex * restrict a,/*const*/ doublecomplex (* restrict c)[3])
{
	if (cuda_vec_on_gpu) {
		const void *dc;
		if ((const void *)c == (const void *)cc_sqrt) dc = d_cc_sqrt;
		else {
			cuk_memcpy_h2d(d_mat_tmp,c,(size_t)Nmat * 3 * sizeof(doublecomplex),1,POSIT);
			dc = d_mat_tmp;
		}
		cuk_mult_self_mat(local_nvoid_Ndip,CudaGetDevVec(a),d_material,dc);
	}
	else {
		size_t i,k;
		const doublecomplex * restrict val;
		for (i = 0,k = 0; i < local_nvoid_Ndip; i++,k += 3) {
			val = c[material[i]];
			a[k]     *= val[0];
			a[k + 1] *= val[1];
			a[k + 2] *= val[2];
		}
	}
}

//======================================================================================================================

void nConj(doublecomplex * restrict a)
{
	if (cuda_vec_on_gpu) cuk_conj(local_nRows,CudaGetDevVec(a));
	else {
		size_t i;
		for (i = 0; i < local_nRows; i++) a[i] = conj(a[i]);
	}
}
