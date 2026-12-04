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

/// <reference types="@stdlib/types"/>



/**
* Interface describing `dla_wwaddw`.
*/
interface Routine {
	/**
	* Adds a vector in doubled-single precision representation
	*
	* @param N - number of columns
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param y - input array
	* @param strideY - stride length for `y`
	* @param w - output array
	* @param strideW - stride length for `w`
	* @returns result
	*/
	( N: number, x: Float64Array, strideX: number, y: Float64Array, strideY: number, w: Float64Array, strideW: number ): Float64Array;

	/**
	* Adds a vector in doubled-single precision representation, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `X`
	* @param y - input array
	* @param strideY - stride length for `y`
	* @param offsetY - starting index for `Y`
	* @param w - output array
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `W`
	* @returns result
	*/
	strided( N: number, x: Float64Array, strideX: number, offsetX: number, y: Float64Array, strideY: number, offsetY: number, w: Float64Array, strideW: number, offsetW: number ): Float64Array;
}

/**
* Adds a vector in doubled-single precision representation
*/
declare var dla_wwaddw: Routine;


// EXPORTS //

export = dla_wwaddw;
