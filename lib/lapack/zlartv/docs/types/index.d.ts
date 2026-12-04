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
* Interface describing `zlartv`.
*/
interface Routine {
	/**
	* Apply a vector of complex plane rotations with real cosines to two complex vectors.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @returns result
	*/
	( N: number, x: Float64Array, strideX: number, y: Float64Array, strideY: number, c: Float64Array, strideC: number, s: Float64Array, strideS: number ): Float64Array;

	/**
	* Apply a vector of complex plane rotations with real cosines to two complex vectors using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param offsetC - starting index for `C`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @returns result
	*/
	strided( N: number, x: Float64Array, strideX: number, offsetX: number, y: Float64Array, strideY: number, offsetY: number, c: Float64Array, strideC: number, offsetC: number, s: Float64Array, strideS: number, offsetS: number ): Float64Array;
}

/**
* Apply a vector of complex plane rotations with real cosines to two complex vectors.
*/
declare var zlartv: Routine;


// EXPORTS //

export = zlartv;
