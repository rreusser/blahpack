/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { Layout } from '@stdlib/types/blas';

/**
* Job specifier for the left singular vectors.
*/
type JobU = 'all-columns' | 'economy' | 'overwrite' | 'none';

/**
* Job specifier for the right singular vectors.
*/
type JobVT = 'all-rows' | 'economy' | 'overwrite' | 'none';

/**
* Interface describing `dgesvd`.
*/
interface Routine {
	/**
	* Computes the singular value decomposition (SVD) of a real M-by-N matrix.
	*
	* @param order - storage layout
	* @param jobu - left singular vector job specifier
	* @param jobvt - right singular vector job specifier
	* @param M - number of rows of `A`
	* @param N - number of columns of `A`
	* @param A - input/output matrix
	* @param LDA - leading dimension of `A`
	* @param s - output array of singular values
	* @param strideS - stride length for `s`
	* @param U - output matrix for the left singular vectors
	* @param LDU - leading dimension of `U`
	* @param VT - output matrix for the right singular vectors (V^T)
	* @param LDVT - leading dimension of `VT`
	* @returns info status code
	*/
	( order: Layout, jobu: JobU, jobvt: JobVT, M: number, N: number, A: Float64Array, LDA: number, s: Float64Array, strideS: number, U: Float64Array, LDU: number, VT: Float64Array, LDVT: number ): number;

	/**
	* Computes the singular value decomposition (SVD) of a real M-by-N matrix using alternative indexing semantics.
	*
	* @param jobu - left singular vector job specifier
	* @param jobvt - right singular vector job specifier
	* @param M - number of rows of `A`
	* @param N - number of columns of `A`
	* @param A - input/output matrix
	* @param strideA1 - stride of dimension 1 of `A`
	* @param strideA2 - stride of dimension 2 of `A`
	* @param offsetA - starting index for `A`
	* @param s - output array of singular values
	* @param strideS - stride length for `s`
	* @param offsetS - starting index for `s`
	* @param U - output matrix for the left singular vectors
	* @param strideU1 - stride of dimension 1 of `U`
	* @param strideU2 - stride of dimension 2 of `U`
	* @param offsetU - starting index for `U`
	* @param VT - output matrix for the right singular vectors (V^T)
	* @param strideVT1 - stride of dimension 1 of `VT`
	* @param strideVT2 - stride of dimension 2 of `VT`
	* @param offsetVT - starting index for `VT`
	* @returns info status code
	*/
	strided( jobu: JobU, jobvt: JobVT, M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, s: Float64Array, strideS: number, offsetS: number, U: Float64Array, strideU1: number, strideU2: number, offsetU: number, VT: Float64Array, strideVT1: number, strideVT2: number, offsetVT: number ): number;
}

/**
* Computes the singular value decomposition (SVD) of a real M-by-N matrix.
*/
declare var dgesvd: Routine;


// EXPORTS //

export = dgesvd;
