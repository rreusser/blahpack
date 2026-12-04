/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `dzasum`.
*/
interface Routine {
	/**
	* Computes the sum of the absolute values of the real and imaginary components of a complex vector.
	*
	* @param N - number of columns
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	( N: number, zx: number, strideX: number, offsetX: number ): Float64Array;

	/**
	* Computes the sum of the absolute values of the real and imaginary components of a complex vector using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( N: number, zx: number, strideX: number, offsetX: number ): Float64Array;
}

/**
* Computes the sum of the absolute values of the real and imaginary components of a complex vector.
*/
declare var dzasum: Routine;


// EXPORTS //

export = dzasum;
