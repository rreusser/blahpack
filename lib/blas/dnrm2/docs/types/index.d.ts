/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `dnrm2`.
*/
interface Routine {
	/**
	* Computes the Euclidean norm of a real double-precision vector.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @returns result
	*/
	( N: number, x: number, stride: number ): Float64Array;

	/**
	* Computes the Euclidean norm of a real double-precision vector using alternative indexing semantics.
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
* Computes the Euclidean norm of a real double-precision vector.
*/
declare var dnrm2: Routine;


// EXPORTS //

export = dnrm2;
