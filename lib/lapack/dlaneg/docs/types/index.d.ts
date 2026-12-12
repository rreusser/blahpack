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
* Interface describing `dlaneg`.
*/
interface Routine {
	/**
	* Computes the Sturm count
	*
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param LLD - output array
	* @param strideLLD - stride length for `LLD`
	* @param sigma - sigma
	* @param pivmin - pivmin
	* @param r - twist index (0-based)
	* @returns result
	*/
	( N: number, d: Float64Array, strideD: number, LLD: Float64Array, strideLLD: number, sigma: number, pivmin: number, r: number ): Float64Array;

	/**
	* Computes the Sturm count, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param LLD - output array
	* @param strideLLD - stride length for `LLD`
	* @param offsetLLD - starting index for `LLD`
	* @param sigma - sigma
	* @param pivmin - pivmin
	* @param r - twist index (0-based)
	* @returns result
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, LLD: Float64Array, strideLLD: number, offsetLLD: number, sigma: number, pivmin: number, r: number ): Float64Array;
}

/**
* Computes the Sturm count
*/
declare var dlaneg: Routine;


// EXPORTS //

export = dlaneg;
