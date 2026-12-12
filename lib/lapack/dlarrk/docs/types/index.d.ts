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
* Interface describing `dlarrk`.
*/
interface Routine {
	/**
	* Computes one eigenvalue of a symmetric tridiagonal matrix to suitable accuracy
	*
	* @param N - number of columns
	* @param iw - index of the eigenvalue to compute (0-based)
	* @param gl - gl
	* @param gu - gu
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param E2 - output array
	* @param strideE2 - stride length for `E2`
	* @param pivmin - pivmin
	* @param reltol - reltol
	* @param w - w
	* @param werr - werr
	* @returns result
	*/
	( N: number, iw: number, gl: number, gu: number, d: Float64Array, strideD: number, E2: Float64Array, strideE2: number, pivmin: number, reltol: number, w: number, werr: number ): Float64Array;

	/**
	* Computes one eigenvalue of a symmetric tridiagonal matrix to suitable accuracy, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param iw - index of the eigenvalue to compute (0-based)
	* @param gl - gl
	* @param gu - gu
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param E2 - output array
	* @param strideE2 - stride of `E`
	* @param offsetE2 - starting index for `E2`
	* @param pivmin - pivmin
	* @param reltol - reltol
	* @param w - w
	* @param werr - werr
	* @returns result
	*/
	strided( N: number, iw: number, gl: number, gu: number, d: Float64Array, strideD: number, offsetD: number, E2: Float64Array, strideE2: number, offsetE2: number, pivmin: number, reltol: number, w: number, werr: number ): Float64Array;
}

/**
* Computes one eigenvalue of a symmetric tridiagonal matrix to suitable accuracy
*/
declare var dlarrk: Routine;


// EXPORTS //

export = dlarrk;
