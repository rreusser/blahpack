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
* Interface describing `dsdot`.
*/
interface Routine {
	/**
	* Computes the dot product of two vectors with extended precision accumulation.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @returns result
	*/
	( N: number, x: Float64Array, strideX: number, y: Float64Array, strideY: number ): Float32Array;

	/**
	* Computes the dot product of two vectors with extended precision accumulation using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @returns result
	*/
	strided( N: number, x: Float64Array, strideX: number, offsetX: number, y: Float64Array, strideY: number, offsetY: number ): Float32Array;
}

/**
* Computes the dot product of two vectors with extended precision accumulation.
*/
declare var dsdot: Routine;


// EXPORTS //

export = dsdot;
