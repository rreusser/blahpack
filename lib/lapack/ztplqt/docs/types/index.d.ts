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
* Interface describing `ztplqt`.
*/
interface Routine {
	/**
	* Computes a blocked LQ factorization of a complex triangular-pentagonal matrix using the compact WY representation for Q.
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param l - l
	* @param mb - mb
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param B - input matrix
	* @param LDB - leading dimension of `B`
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @returns result
	*/
	( order: Layout, M: number, N: number, l: number, mb: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number, T: Float64Array, LDT: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Computes a blocked LQ factorization of a complex triangular-pentagonal matrix using the compact WY representation for Q., using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param l - l
	* @param mb - mb
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - input matrix
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param T - input matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( M: number, N: number, l: number, mb: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Computes a blocked LQ factorization of a complex triangular-pentagonal matrix using the compact WY representation for Q.
*/
declare var ztplqt: Routine;


// EXPORTS //

export = ztplqt;
