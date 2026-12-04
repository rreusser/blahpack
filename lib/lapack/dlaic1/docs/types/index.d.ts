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
* Interface describing `dlaic1`.
*/
interface Routine {
	/**
	* Applies one step of incremental condition estimation
	*
	* @param job - job
	* @param j - j
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param sest - sest
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param gamma - gamma
	* @param sestpr - sestpr
	* @param s - s
	* @param c - c
	* @returns result
	*/
	( job: number, j: number, x: Float64Array, strideX: number, sest: number, w: Float64Array, strideW: number, gamma: number, sestpr: number, s: number, c: number ): Float64Array;

	/**
	* Applies one step of incremental condition estimation, using alternative indexing semantics.
	*
	* @param job - job
	* @param j - j
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `X`
	* @param sest - sest
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `W`
	* @param gamma - gamma
	* @param sestpr - sestpr
	* @param s - s
	* @param c - c
	* @returns result
	*/
	strided( job: number, j: number, x: Float64Array, strideX: number, offsetX: number, sest: number, w: Float64Array, strideW: number, offsetW: number, gamma: number, sestpr: number, s: number, c: number ): Float64Array;
}

/**
* Applies one step of incremental condition estimation
*/
declare var dlaic1: Routine;


// EXPORTS //

export = dlaic1;
