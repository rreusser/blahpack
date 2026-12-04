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
* Interface describing `izmax1`.
*/
interface Routine {
	/**
	* Finds the index of the first vector element of maximum absolute value.
	*
	* @param N - number of columns
	* @param ZX - `ZX`
	* @param strideZX - stride of `ZX`
	* @returns result
	*/
	( N: number, ZX: Float64Array, strideZX: number ): Float64Array;

	/**
	* Finds the index of the first vector element of maximum absolute value using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param ZX - `ZX`
	* @param strideZX - stride of `ZX`
	* @param offsetZX - starting index for `ZX`
	* @returns result
	*/
	strided( N: number, ZX: Float64Array, strideZX: number, offsetZX: number ): Float64Array;
}

/**
* Finds the index of the first vector element of maximum absolute value.
*/
declare var izmax1: Routine;


// EXPORTS //

export = izmax1;
