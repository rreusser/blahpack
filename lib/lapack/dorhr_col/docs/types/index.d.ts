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
* Interface describing `dorhr_col`.
*/
interface Routine {
	/**
	* TODO: Add description for DORHR_COL.
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param nb - nb
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param d - output array
	* @param strideD - stride length for `d`
	* @returns result
	*/
	( order: Layout, M: number, N: number, nb: number, A: Float64Array, LDA: number, T: Float64Array, LDT: number, d: Float64Array, strideD: number ): Float64Array;

	/**
	* TODO: Add description for DORHR_COL., using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param nb - nb
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param T - input matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param d - output array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @returns result
	*/
	strided( M: number, N: number, nb: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, d: Float64Array, strideD: number, offsetD: number ): Float64Array;
}

/**
* TODO: Add description for DORHR_COL.
*/
declare var dorhr_col: Routine;


// EXPORTS //

export = dorhr_col;
