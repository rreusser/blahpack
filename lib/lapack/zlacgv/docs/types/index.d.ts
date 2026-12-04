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
* Interface describing `zlacgv`.
*/
interface Routine {
	/**
	* Conjugate a complex vector in-place.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @returns result
	*/
	( N: number, x: number, stride: number ): Float64Array;

	/**
	* Conjugate a complex vector in-place using alternative indexing semantics.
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
* Conjugate a complex vector in-place.
*/
declare var zlacgv: Routine;


// EXPORTS //

export = zlacgv;
