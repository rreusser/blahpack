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
* Interface describing `zgelqt3`.
*/
interface Routine {
	/**
	* Recursively compute an LQ factorization of a complex M-by-N matrix using the compact WY representation of Q.
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param T - output matrix
	* @param LDT - leading dimension of `T`
	* @returns result
	*/
	( order: Layout, M: number, N: number, A: Float64Array, LDA: number, T: Float64Array, LDT: number ): Float64Array;

	/**
	* Recursively compute an LQ factorization of a complex M-by-N matrix using the compact WY representation of Q., using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param T - output matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @returns result
	*/
	strided( M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number ): Float64Array;
}

/**
* Recursively compute an LQ factorization of a complex M-by-N matrix using the compact WY representation of Q.
*/
declare var zgelqt3: Routine;


// EXPORTS //

export = zgelqt3;
