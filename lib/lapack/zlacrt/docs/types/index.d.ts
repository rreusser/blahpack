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
* Interface describing `zlacrt`.
*/
interface Routine {
	/**
	* Applies a plane rotation to two complex vectors, where both the cosine.
	*
	* @param N - number of columns
	* @param cx - `cx`
	* @param strideX - stride of `X`
	* @param cy - `cy`
	* @param strideY - stride of `Y`
	* @param c - `c`
	* @param s - `s`
	* @returns result
	*/
	( N: number, cx: number, strideX: number, cy: number, strideY: number, c: number, s: number ): Float64Array;

	/**
	* Applies a plane rotation to two complex vectors, where both the cosine using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param cx - `cx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param cy - `cy`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @param c - `c`
	* @param s - `s`
	* @returns result
	*/
	strided( N: number, cx: number, strideX: number, offsetX: number, cy: number, strideY: number, offsetY: number, c: number, s: number ): Float64Array;
}

/**
* Applies a plane rotation to two complex vectors, where both the cosine.
*/
declare var zlacrt: Routine;


// EXPORTS //

export = zlacrt;
