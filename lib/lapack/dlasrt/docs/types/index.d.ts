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
* Interface describing `dlasrt`.
*/
interface Routine {
	/**
	* Sort an array of doubles in increasing or decreasing order using quicksort.
	*
	* @param id - `id`
	* @param N - number of columns
	* @param d - `d`
	* @param stride - stride of ``
	* @returns result
	*/
	( id: number, N: number, d: number, stride: number ): Float64Array;

	/**
	* Sort an array of doubles in increasing or decreasing order using quicksort using alternative indexing semantics.
	*
	* @param id - `id`
	* @param N - number of columns
	* @param d - `d`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @returns result
	*/
	strided( id: number, N: number, d: number, stride: number, offset: number ): Float64Array;
}

/**
* Sort an array of doubles in increasing or decreasing order using quicksort.
*/
declare var dlasrt: Routine;


// EXPORTS //

export = dlasrt;
