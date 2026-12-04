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
* Interface describing `dgeqrfp`.
*/
interface Routine {
	/**
	* Computes a QR factorization of a real M-by-N matrix A = Q * R with non-negative diagonal elements of R.
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param TAU - output array of scalar factors
	* @param strideTAU - stride of `TAU`
	* @param WORK - workspace array
	* @returns status code
	*/
	( order: Layout, M: number, N: number, A: Float64Array, LDA: number, TAU: Float64Array, strideTAU: number, WORK: Float64Array ): number;

	/**
	* Computes a QR factorization of a real M-by-N matrix A = Q * R with non-negative diagonal elements of R, using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of the first dimension of `A`
	* @param strideA2 - stride of the second dimension of `A`
	* @param offsetA - starting index for `A`
	* @param TAU - output array of scalar factors
	* @param strideTAU - stride of `TAU`
	* @param offsetTAU - starting index for `TAU`
	* @param WORK - workspace array
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns status code
	*/
	strided( M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, TAU: Float64Array, strideTAU: number, offsetTAU: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): number;
}

/**
* Computes a QR factorization of a real M-by-N matrix A = Q * R with non-negative diagonal elements of R.
*/
declare var dgeqrfp: Routine;


// EXPORTS //

export = dgeqrfp;
