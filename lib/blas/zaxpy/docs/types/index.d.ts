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
* Interface describing `zaxpy`.
*/
interface Routine {
	/**
	* Scales a complex double-precision vector by a complex constant and adds.
	*
	* @param N - number of columns
	* @param za - `za`
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param zy - `zy`
	* @param strideY - stride of `Y`
	* @returns result
	*/
	( N: number, za: number, zx: number, strideX: number, zy: number, strideY: number ): Float64Array;

	/**
	* Scales a complex double-precision vector by a complex constant and adds using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param za - `za`
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param zy - `zy`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @returns result
	*/
	strided( N: number, za: number, zx: number, strideX: number, offsetX: number, zy: number, strideY: number, offsetY: number ): Float64Array;
}

/**
* Scales a complex double-precision vector by a complex constant and adds.
*/
declare var zaxpy: Routine;


// EXPORTS //

export = zaxpy;
