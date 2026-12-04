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
* Interface describing `dzsum1`.
*/
interface Routine {
	/**
	* Takes the sum of the absolute values of a complex vector and returns a.
	*
	* @param N - number of columns
	* @param CX - `CX`
	* @param strideCX - stride of `CX`
	* @returns result
	*/
	( N: number, CX: Float64Array, strideCX: number ): Float64Array;

	/**
	* Takes the sum of the absolute values of a complex vector and returns a using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param CX - `CX`
	* @param strideCX - stride of `CX`
	* @param offsetCX - starting index for `CX`
	* @returns result
	*/
	strided( N: number, CX: Float64Array, strideCX: number, offsetCX: number ): Float64Array;
}

/**
* Takes the sum of the absolute values of a complex vector and returns a.
*/
declare var dzsum1: Routine;


// EXPORTS //

export = dzsum1;
