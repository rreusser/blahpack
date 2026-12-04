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
* Interface describing `drscl`.
*/
interface Routine {
	/**
	* Scales a vector by the reciprocal of a scalar, performing the scaling.
	*
	* @param N - number of columns
	* @param sa - `sa`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @returns result
	*/
	( N: number, sa: number, x: Float64Array, strideX: number ): Float64Array;

	/**
	* Scales a vector by the reciprocal of a scalar, performing the scaling using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param sa - `sa`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( N: number, sa: number, x: Float64Array, strideX: number, offsetX: number ): Float64Array;
}

/**
* Scales a vector by the reciprocal of a scalar, performing the scaling.
*/
declare var drscl: Routine;


// EXPORTS //

export = drscl;
