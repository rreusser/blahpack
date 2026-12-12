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
* Interface describing `zlasyf_aa`.
*/
interface Routine {
	/**
	* Factorize a panel of a complex symmetric matrix using Aasen's algorithm.
	*
	* @param order - storage layout
	* @param uplo - specifies the operation type
	* @param j1 - location of the first row/column of the panel within the enclosing submatrix (0-based: 0 or 1)
	* @param M - number of rows
	* @param nb - nb
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param H - input matrix
	* @param LDH - leading dimension of `H`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @returns result
	*/
	( order: Layout, uplo: string, j1: number, M: number, nb: number, A: Float64Array, LDA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, H: Float64Array, LDH: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Factorize a panel of a complex symmetric matrix using Aasen's algorithm., using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param j1 - location of the first row/column of the panel within the enclosing submatrix (0-based: 0 or 1)
	* @param M - number of rows
	* @param nb - nb
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param H - input matrix
	* @param strideH1 - stride of `H`
	* @param strideH2 - stride of `H`
	* @param offsetH - starting index for `H`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( uplo: string, j1: number, M: number, nb: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, H: Float64Array, strideH1: number, strideH2: number, offsetH: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Factorize a panel of a complex symmetric matrix using Aasen's algorithm.
*/
declare var zlasyf_aa: Routine;


// EXPORTS //

export = zlasyf_aa;
