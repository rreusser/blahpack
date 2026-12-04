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



/**
* Interface describing `zheswapr`.
*/
interface Routine {
	/**
	* Applies an elementary permutation to a complex Hermitian matrix
	*
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param a - input array
	* @param strideA - stride length for `a`
	* @param lda - lda
	* @param i1 - i1
	* @param i2 - i2
	* @returns result
	*/
	( uplo: string, N: number, a: Float64Array, strideA: number, lda: number, i1: number, i2: number ): Float64Array;

	/**
	* Applies an elementary permutation to a complex Hermitian matrix, using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param a - input array
	* @param strideA - stride length for `a`
	* @param offsetA - starting index for `A`
	* @param lda - lda
	* @param i1 - i1
	* @param i2 - i2
	* @returns result
	*/
	strided( uplo: string, N: number, a: Float64Array, strideA: number, offsetA: number, lda: number, i1: number, i2: number ): Float64Array;
}

/**
* Applies an elementary permutation to a complex Hermitian matrix
*/
declare var zheswapr: Routine;


// EXPORTS //

export = zheswapr;
