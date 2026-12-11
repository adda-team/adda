/* Calculate local matrix-vector product using a 3-component batched 3D cuFFT convolution on GPU.
 * This code is special for CUDA mode.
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
#ifdef SPARSE
#	error "This file is incompatible with SPARSE"
#	undef SPARSE
#endif

#include "const.h" // keep this first
// project headers
#include "comm.h"
#include "cudacore.h"
#include "fft.h"
#include "io.h"
#include "prec_time.h"
#include "vars.h"
// system headers
#include <stdlib.h>

// SEMI-GLOBAL VARIABLES

// defined and initialized in fft.c
extern const size_t DsizeY,DsizeZ,RsizeY;
// defined and initialized in timing.c
extern size_t TotalMatVec;

// EXTERNAL FUNCTIONS

#ifdef PRECISE_TIMING
// calculator.c
void FreeEverything(void);
#endif

//======================================================================================================================

void MatVec(doublecomplex * restrict argvec,    // the argument vector
            doublecomplex * restrict resultvec, // the result vector
            double *inprod,                     // the resulting inner product
            const bool her,                     // whether Hermitian transpose of the matrix is used
            TIME_TYPE *timing,                  // this variable is incremented by total time
            TIME_TYPE *comm_timing)             // this variable is incremented by communication time
/* Matrix-vector product A.x = x + S.D.(S.x) (plus reflected S.R.(S.x) if surface is present) executed entirely on GPU.
 * During IterativeSolver(), cuda_vec_on_gpu is true so argvec and resultvec are resolved directly to their persistent
 * GPU device buffers without any host-device transfers.
 */
{
	const bool ipr = (inprod != NULL);
	const bool transposed = (!reduced_FFT) && her;
	const void *d_in;
	void *d_out;
	double *pt_ptr = NULL;
#ifdef PRECISE_TIMING
	double pt_sec[7];
	pt_ptr = pt_sec;
#endif

	TIME_TYPE tstart = GET_TIME();
	if (ipr && !ipr_required) LogError(ONE_POS,"Incompatibility error in MatVec");
	if (ipr) *inprod = 0.0;

	if (cuda_vec_on_gpu) {
		d_in  = CudaGetDevVec(argvec);
		d_out = CudaGetDevVec(resultvec);
	}
	else {
		cuk_memcpy_h2d(d_argvec,argvec,local_nRows * sizeof(doublecomplex),1,POSIT);
		d_in  = d_argvec;
		d_out = d_resultvec;
	}

	cuk_matvec_exec(local_nvoid_Ndip,gridX,gridY,gridZ,DsizeY,DsizeZ,RsizeY,(int)reduced_FFT,(int)transposed,(int)her,
		(int)ipr,d_material,d_position,d_cc_sqrt,d_Dmatrix,surface ? d_Rmatrix : NULL,d_Xmatrix,
		surface ? d_XmatrixR : NULL,d_in,d_out,inprod,pt_ptr,POSIT);

	if (!cuda_vec_on_gpu) cuk_memcpy_d2h(resultvec,d_resultvec,local_nRows * sizeof(doublecomplex),0,POSIT);
	if (ipr) MyInnerProduct(inprod,double_type,1,comm_timing);

#ifdef PRECISE_TIMING
	if (IFROOT) {
		const double t_arith = pt_sec[0] + pt_sec[2] + pt_sec[4];
		const double t_fft   = pt_sec[1] + pt_sec[3];
		PrintBoth(logfile,
			"~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
			"                MatVec timing              \n"
			"~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~\n"
			"Arith1 = "FFORMPT"    Arithmetics = "FFORMPT"\n"
			"FFT3Df = "FFORMPT"    FFT         = "FFORMPT"\n"
			"Arith3 = "FFORMPT"          Total = "FFORMPT"\n"
			"FFT3Db = "FFORMPT"\n"
			"Arith5 = "FFORMPT"\n"
			"InProd = "FFORMPT"\n\n",
			pt_sec[0],t_arith,pt_sec[1],t_fft,pt_sec[2],pt_sec[6],pt_sec[3],pt_sec[4],pt_sec[5]);
		PRINTFB("\nPrecise timing is complete. Finishing execution.\n");
	}
	FreeEverything();
	Stop(EXIT_SUCCESS);
#endif
	(*timing) += GET_TIME() - tstart;
	TotalMatVec++;
}
