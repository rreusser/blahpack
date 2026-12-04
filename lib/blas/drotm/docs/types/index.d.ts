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
* Interface describing `drotm`.
*/
interface Routine {
	/**
	* Applies a modified Givens plane rotation.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param param - `param`
	* @returns result
	*/
	( N: number, x: Float64Array, strideX: number, y: Float64Array, strideY: number, param: Float64Array ): Float64Array;

	/**
	* Applies a modified Givens plane rotation using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @param param - `param`
	* @param strideParam - stride of `Param`
	* @param offsetParam - starting index for `Param`
	* @returns result
	*/
	strided( N: number, x: Float64Array, strideX: number, offsetX: number, y: Float64Array, strideY: number, offsetY: number, param: Float64Array, strideParam: number, offsetParam: number ): Float64Array;
}

/**
* Applies a modified Givens plane rotation.
*/
declare var drotm: Routine;


// EXPORTS //

export = drotm;
