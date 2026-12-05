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
* Interface describing `dlarfg`.
*/
interface Routine {
	/**
	* Generates a real elementary reflector H of order N, such that.
	*
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param offsetAlpha - starting index for `Alpha`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param tau - `tau`
	* @param offsetTau - starting index for `Tau`
	* @returns result
	*/
	( N: number, alpha: number, offsetAlpha: number, x: Float64Array, strideX: number, tau: number, offsetTau: number ): Float64Array;

	/**
	* Generates a real elementary reflector H of order N, such that using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param offsetAlpha - starting index for `Alpha`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param tau - `tau`
	* @param offsetTau - starting index for `Tau`
	* @returns result
	*/
	strided( N: number, alpha: number, offsetAlpha: number, x: Float64Array, strideX: number, offsetX: number, tau: number, offsetTau: number ): Float64Array;
}

/**
* Generates a real elementary reflector H of order N, such that.
*/
declare var dlarfg: Routine;


// EXPORTS //

export = dlarfg;
