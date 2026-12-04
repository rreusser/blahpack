/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/**
* Interface describing `idamax`.
*/
interface Routine {
	/**
	* Finds the index of the first element having the maximum absolute value.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @returns result
	*/
	( N: number, x: Float64Array, strideX: number ): Float64Array;

	/**
	* Finds the index of the first element having the maximum absolute value using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( N: number, x: Float64Array, strideX: number, offsetX: number ): Float64Array;
}

/**
* Finds the index of the first element having the maximum absolute value.
*/
declare var idamax: Routine;


// EXPORTS //

export = idamax;
