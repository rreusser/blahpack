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
* Interface describing `dscal`.
*/
interface Routine {
	/**
	* Multiplies a double-precision floating-point vector by a constant.
	*
	* @param N - number of columns
	* @param da - `da`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	( N: number, da: number, x: Float64Array, strideX: number, offsetX: number ): Float64Array;
}

/**
* Multiplies a double-precision floating-point vector by a constant.
*/
declare var dscal: Routine;


// EXPORTS //

export = dscal;
