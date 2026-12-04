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
* Interface describing `izamax`.
*/
interface Routine {
	/**
	* Finds the index of the element having the maximum sum of absolute values of.
	*
	* @param N - number of columns
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @returns result
	*/
	( N: number, zx: number, strideX: number ): Float64Array;

	/**
	* Finds the index of the element having the maximum sum of absolute values of using alternative indexing semantics.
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
* Finds the index of the element having the maximum sum of absolute values of.
*/
declare var izamax: Routine;


// EXPORTS //

export = izamax;
