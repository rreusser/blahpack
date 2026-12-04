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
* Interface describing `dlarrr`.
*/
interface Routine {
	/**
	* Tests whether a symmetric tridiagonal matrix warrants expensive computations for high relative accuracy
	*
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param e - output array
	* @param strideE - stride length for `e`
	* @returns result
	*/
	( N: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number ): Float64Array;

	/**
	* Tests whether a symmetric tridiagonal matrix warrants expensive computations for high relative accuracy, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param e - output array
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `E`
	* @returns result
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number ): Float64Array;
}

/**
* Tests whether a symmetric tridiagonal matrix warrants expensive computations for high relative accuracy
*/
declare var dlarrr: Routine;


// EXPORTS //

export = dlarrr;
