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
* Interface describing `zgesc2`.
*/
interface Routine {
	/**
	* Solves a system of linear equations `A * X = scale * RHS` with a general.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param RHS - `RHS`
	* @param strideRHS - stride of `RHS`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param JPIV - `JPIV`
	* @param strideJPIV - stride of `JPIV`
	* @param scale - `scale`
	* @returns result
	*/
	( N: number, A: Float64Array, LDA: number, RHS: Float64Array, strideRHS: number, IPIV: Int32Array, strideIPIV: number, JPIV: Int32Array, strideJPIV: number, scale: number ): Float64Array;

	/**
	* Solves a system of linear equations `A * X = scale * RHS` with a general using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param RHS - `RHS`
	* @param strideRHS - stride of `RHS`
	* @param offsetRHS - starting index for `RHS`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param JPIV - `JPIV`
	* @param strideJPIV - stride of `JPIV`
	* @param offsetJPIV - starting index for `JPIV`
	* @param scale - `scale`
	* @returns result
	*/
	strided( N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, RHS: Float64Array, strideRHS: number, offsetRHS: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, JPIV: Int32Array, strideJPIV: number, offsetJPIV: number, scale: number ): Float64Array;
}

/**
* Solves a system of linear equations `A * X = scale * RHS` with a general.
*/
declare var zgesc2: Routine;


// EXPORTS //

export = zgesc2;
