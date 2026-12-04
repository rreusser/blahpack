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
* Interface describing `zdrot`.
*/
interface Routine {
	/**
	* Applies a real plane rotation to a pair of complex double-precision vectors:.
	*
	* @param N - number of columns
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param zy - `zy`
	* @param strideY - stride of `Y`
	* @param c - `c`
	* @param s - `s`
	* @returns result
	*/
	( N: number, zx: number, strideX: number, zy: number, strideY: number, c: number, s: number ): Float64Array;

	/**
	* Applies a real plane rotation to a pair of complex double-precision vectors: using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param zx - `zx`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param zy - `zy`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @param c - `c`
	* @param s - `s`
	* @returns result
	*/
	strided( N: number, zx: number, strideX: number, offsetX: number, zy: number, strideY: number, offsetY: number, c: number, s: number ): Float64Array;
}

/**
* Applies a real plane rotation to a pair of complex double-precision vectors:.
*/
declare var zdrot: Routine;


// EXPORTS //

export = zdrot;
