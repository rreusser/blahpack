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

/**
* Interface describing `dlaruv`.
*/
interface Routine {
	/**
	* Returns a vector of n random real numbers from a uniform (0,1) distribution.
	*
	* @param iseed - `iseed`
	* @param strideISEED - stride of `ISEED`
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @returns result
	*/
	( iseed: Float64Array, strideISEED: number, N: number, x: Float64Array, strideX: number ): Float64Array;

	/**
	* Returns a vector of n random real numbers from a uniform (0,1) distribution using alternative indexing semantics.
	*
	* @param iseed - `iseed`
	* @param strideISEED - stride of `ISEED`
	* @param offsetISEED - starting index for `ISEED`
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( iseed: Float64Array, strideISEED: number, offsetISEED: number, N: number, x: Float64Array, strideX: number, offsetX: number ): Float64Array;
}

/**
* Returns a vector of n random real numbers from a uniform (0,1) distribution.
*/
declare var dlaruv: Routine;


// EXPORTS //

export = dlaruv;
