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

/**
* Interface describing `zpoequ`.
*/
interface Routine {
	/**
	* Computes row and column scalings intended to equilibrate a Hermitian positive.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @returns result
	*/
	( N: number, A: Float64Array, LDA: number, s: Float64Array, strideS: number ): Float64Array;

	/**
	* Computes row and column scalings intended to equilibrate a Hermitian positive using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @returns result
	*/
	strided( N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, s: Float64Array, strideS: number, offsetS: number, scond: number, amax: number ): Float64Array;
}

/**
* Computes row and column scalings intended to equilibrate a Hermitian positive.
*/
declare var zpoequ: Routine;


// EXPORTS //

export = zpoequ;
