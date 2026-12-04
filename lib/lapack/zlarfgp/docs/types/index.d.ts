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

/// <reference types="@stdlib/types"/>



/**
* Interface describing `zlarfgp`.
*/
interface Routine {
	/**
	* Generates a complex elementary reflector with non-negative beta
	*
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param x - input array
	* @param stride - stride length for `x`
	* @param tau - tau
	* @returns result
	*/
	( N: number, alpha: any, x: Float64Array, stride: number, tau: any ): Float64Array;

	/**
	* Generates a complex elementary reflector with non-negative beta, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param x - input array
	* @param stride - stride length for `x`
	* @param offset - starting index for ``
	* @param tau - tau
	* @returns result
	*/
	strided( N: number, alpha: any, x: Float64Array, stride: number, offset: number, tau: any ): Float64Array;
}

/**
* Generates a complex elementary reflector with non-negative beta
*/
declare var zlarfgp: Routine;


// EXPORTS //

export = zlarfgp;
