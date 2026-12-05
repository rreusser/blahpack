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
* Interface describing `zungtsqr_row`.
*/
interface Routine {
	/**
	* Generates an M-by-N complex matrix Q with orthonormal columns from the output of ZLATSQR using a row-block (GETT) sweep
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param mb - mb
	* @param nb - nb
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @returns result
	*/
	( order: Layout, M: number, N: number, mb: number, nb: number, A: Float64Array, LDA: number, T: Float64Array, LDT: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Generates an M-by-N complex matrix Q with orthonormal columns from the output of ZLATSQR using a row-block (GETT) sweep, using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param mb - mb
	* @param nb - nb
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param T - input matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( M: number, N: number, mb: number, nb: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Generates an M-by-N complex matrix Q with orthonormal columns from the output of ZLATSQR using a row-block (GETT) sweep
*/
declare var zungtsqr_row: Routine;


// EXPORTS //

export = zungtsqr_row;
