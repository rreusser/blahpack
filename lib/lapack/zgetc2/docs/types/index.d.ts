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

/**
* Interface describing `zgetc2`.
*/
interface Routine {
	/**
	* Computes an LU factorization with complete pivoting of a general N-by-N complex matrix.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param JPIV - `JPIV`
	* @param strideJPIV - stride of `JPIV`
	* @returns result
	*/
	( N: number, A: Float64Array, LDA: number, IPIV: Int32Array, strideIPIV: number, JPIV: Int32Array, strideJPIV: number ): Float64Array;

	/**
	* Computes an LU factorization with complete pivoting of a general N-by-N complex matrix using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param JPIV - `JPIV`
	* @param strideJPIV - stride of `JPIV`
	* @param offsetJPIV - starting index for `JPIV`
	* @returns result
	*/
	strided( N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, JPIV: Int32Array, strideJPIV: number, offsetJPIV: number ): Float64Array;
}

/**
* Computes an LU factorization with complete pivoting of a general N-by-N complex matrix.
*/
declare var zgetc2: Routine;


// EXPORTS //

export = zgetc2;
