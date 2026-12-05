/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `dasum`.
*/
interface Routine {
	/**
	* Computes the sum of absolute values of a double-precision floating-point vector.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @returns result
	*/
	( N: number, x: number, stride: number ): Float64Array;

	/**
	* Computes the sum of absolute values of a double-precision floating-point vector using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @returns result
	*/
	strided( N: number, x: number, stride: number, offset: number ): Float64Array;
}

/**
* Computes the sum of absolute values of a double-precision floating-point vector.
*/
declare var dasum: Routine;


// EXPORTS //

export = dasum;
