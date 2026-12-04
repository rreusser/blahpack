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
* Interface describing `zlapll`.
*/
interface Routine {
	/**
	* Measures the linear dependence of two vectors X and Y by computing the.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param ssmin - `ssmin`
	* @returns result
	*/
	( N: number, x: Float64Array, strideX: number, y: Float64Array, strideY: number, ssmin: number ): Float64Array;

	/**
	* Measures the linear dependence of two vectors X and Y by computing the using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @param ssmin - `ssmin`
	* @returns result
	*/
	strided( N: number, x: Float64Array, strideX: number, offsetX: number, y: Float64Array, strideY: number, offsetY: number, ssmin: number ): Float64Array;
}

/**
* Measures the linear dependence of two vectors X and Y by computing the.
*/
declare var zlapll: Routine;


// EXPORTS //

export = zlapll;
