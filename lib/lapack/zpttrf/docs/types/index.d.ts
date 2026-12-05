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
* Interface describing `zpttrf`.
*/
interface Routine {
	/**
	* Computes the L*D*L^H factorization of a complex Hermitian positive definite tridiagonal matrix.
	*
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param e - `e`
	* @param strideE - stride of `E`
	* @returns result
	*/
	( N: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number ): Float64Array;

	/**
	* Computes the L*D*L^H factorization of a complex Hermitian positive definite tridiagonal matrix using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param e - `e`
	* @param strideE - stride of `E`
	* @param offsetE - starting index for `E`
	* @returns result
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number ): Float64Array;
}

/**
* Computes the L*D*L^H factorization of a complex Hermitian positive definite tridiagonal matrix.
*/
declare var zpttrf: Routine;


// EXPORTS //

export = zpttrf;
