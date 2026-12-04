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
* Interface describing `zlag2c`.
*/
interface Routine {
	/**
	* Converts a complex double precision matrix to a complex single precision matrix
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param A - output matrix
	* @param LDA - leading dimension of `A`
	* @returns result
	*/
	( order: Layout, M: number, N: number, A: Float64Array, LDA: number, A: Float64Array, LDA: number ): Float64Array;

	/**
	* Converts a complex double precision matrix to a complex single precision matrix, using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param A - output matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @returns result
	*/
	strided( M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number ): Float64Array;
}

/**
* Converts a complex double precision matrix to a complex single precision matrix
*/
declare var zlag2c: Routine;


// EXPORTS //

export = zlag2c;
