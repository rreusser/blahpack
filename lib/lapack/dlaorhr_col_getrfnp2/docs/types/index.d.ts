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
* Interface describing `dlaorhr_col_getrfnp2`.
*/
interface Routine {
	/**
	* Computes the modified LU factorization without pivoting of a general M-by-N matrix (recursive kernel).
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param d - output array
	* @param strideD - stride length for `d`
	* @returns result
	*/
	( order: Layout, M: number, N: number, A: Float64Array, LDA: number, d: Float64Array, strideD: number ): Float64Array;

	/**
	* Computes the modified LU factorization without pivoting of a general M-by-N matrix (recursive kernel)., using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param d - output array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @returns result
	*/
	strided( M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, d: Float64Array, strideD: number, offsetD: number ): Float64Array;
}

/**
* Computes the modified LU factorization without pivoting of a general M-by-N matrix (recursive kernel).
*/
declare var dlaorhr_col_getrfnp2: Routine;


// EXPORTS //

export = dlaorhr_col_getrfnp2;
