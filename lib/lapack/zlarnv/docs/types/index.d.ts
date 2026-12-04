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
* Interface describing `zlarnv`.
*/
interface Routine {
	/**
	* Returns a vector of complex random numbers from a uniform or normal distribution.
	*
	* @param idist - `idist`
	* @param iseed - `iseed`
	* @param strideISEED - stride of `ISEED`
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @returns result
	*/
	( idist: number, iseed: Float64Array, strideISEED: number, N: number, x: number, stride: number ): Float64Array;

	/**
	* Returns a vector of complex random numbers from a uniform or normal distribution using alternative indexing semantics.
	*
	* @param idist - `idist`
	* @param iseed - `iseed`
	* @param strideISEED - stride of `ISEED`
	* @param offsetISEED - starting index for `ISEED`
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @returns result
	*/
	strided( idist: number, iseed: Float64Array, strideISEED: number, offsetISEED: number, N: number, x: number, stride: number, offset: number ): Float64Array;
}

/**
* Returns a vector of complex random numbers from a uniform or normal distribution.
*/
declare var zlarnv: Routine;


// EXPORTS //

export = zlarnv;
