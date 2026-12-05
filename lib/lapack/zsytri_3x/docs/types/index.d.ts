/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { Layout } from '@stdlib/types/blas';

/**
* Interface describing `zsytri_3x`.
*/
interface Routine {
	/**
	* Compute the inverse of a complex symmetric indefinite matrix using the factorization computed by zsytrf_rk (worker routine called by zsytri_3)
	*
	* @param order - storage layout
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param nb - nb
	* @returns result
	*/
	( order: Layout, uplo: string, N: number, A: Float64Array, LDA: number, e: Float64Array, strideE: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, WORK: Float64Array, strideWORK: number, nb: number ): Float64Array;

	/**
	* Compute the inverse of a complex symmetric indefinite matrix using the factorization computed by zsytrf_rk (worker routine called by zsytri_3), using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `E`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @param nb - nb
	* @returns result
	*/
	strided( uplo: string, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, e: Float64Array, strideE: number, offsetE: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, WORK: Float64Array, strideWORK: number, offsetWORK: number, nb: number ): Float64Array;
}

/**
* Compute the inverse of a complex symmetric indefinite matrix using the factorization computed by zsytrf_rk (worker routine called by zsytri_3)
*/
declare var zsytri_3x: Routine;


// EXPORTS //

export = zsytri_3x;
