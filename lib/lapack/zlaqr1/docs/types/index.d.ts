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
* Interface describing `zlaqr1`.
*/
interface Routine {
	/**
	* CABS1 = |Re(z)| + |Im(z)|.
	*
	* @param v - `v`
	* @param idx - `idx`
	* @returns result
	*/
	( v: Float64Array, idx: number ): Float64Array;

	/**
	* CABS1 = |Re(z)| + |Im(z)| using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param H - `H`
	* @param strideH1 - stride of `H`
	* @param strideH2 - stride of `H`
	* @param offsetH - starting index for `H`
	* @param s1 - `s1`
	* @param s2 - `s2`
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param offsetV - starting index for `V`
	* @returns result
	*/
	strided( N: number, H: Float64Array, strideH1: number, strideH2: number, offsetH: number, s1: number, s2: number, v: Float64Array, strideV: number, offsetV: number ): Float64Array;
}

/**
* CABS1 = |Re(z)| + |Im(z)|.
*/
declare var zlaqr1: Routine;


// EXPORTS //

export = zlaqr1;
