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
* Interface describing `drotmg`.
*/
interface Routine {
	/**
	* Constructs a modified Givens plane rotation.
	*
	* @param D - `D`
	* @param x1 - `x1`
	* @param dy1 - `dy1`
	* @param param - `param`
	* @returns result
	*/
	( D: Float64Array, x1: number, dy1: number, param: Float64Array ): Float64Array;

	/**
	* Constructs a modified Givens plane rotation using alternative indexing semantics.
	*
	* @param D - `D`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param x1 - `x1`
	* @param strideX1 - stride of `X`
	* @param offsetX1 - starting index for `X1`
	* @param dy1 - `dy1`
	* @param param - `param`
	* @param strideParam - stride of `Param`
	* @param offsetParam - starting index for `Param`
	* @returns result
	*/
	strided( D: Float64Array, strideD: number, offsetD: number, x1: number, strideX1: number, offsetX1: number, dy1: number, param: Float64Array, strideParam: number, offsetParam: number ): Float64Array;
}

/**
* Constructs a modified Givens plane rotation.
*/
declare var drotmg: Routine;


// EXPORTS //

export = drotmg;
