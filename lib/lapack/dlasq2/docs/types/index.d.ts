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
* Interface describing `dlasq2`.
*/
interface Routine {
	/**
	* Computes all the eigenvalues of the symmetric positive definite tridiagonal.
	*
	* @param N - number of columns
	* @param z - `z`
	* @param stride - stride of ``
	* @returns result
	*/
	( N: number, z: number, stride: number ): Float64Array;

	/**
	* Computes all the eigenvalues of the symmetric positive definite tridiagonal using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param z - `z`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @returns result
	*/
	strided( N: number, z: number, stride: number, offset: number ): Float64Array;
}

/**
* Computes all the eigenvalues of the symmetric positive definite tridiagonal.
*/
declare var dlasq2: Routine;


// EXPORTS //

export = dlasq2;
