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
* Interface describing `zrscl`.
*/
interface Routine {
	/**
	* Multiplies a complex vector by the reciprocal of a complex scalar.
	*
	* @param N - number of columns
	* @param a - `a`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @returns result
	*/
	( N: number, a: number, x: Float64Array, strideX: number ): Float64Array;

	/**
	* Multiplies a complex vector by the reciprocal of a complex scalar using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param a - `a`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( N: number, a: number, x: Float64Array, strideX: number, offsetX: number ): Float64Array;
}

/**
* Multiplies a complex vector by the reciprocal of a complex scalar.
*/
declare var zrscl: Routine;


// EXPORTS //

export = zrscl;
