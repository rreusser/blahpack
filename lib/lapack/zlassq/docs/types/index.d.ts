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
* Interface describing `zlassq`.
*/
interface Routine {
	/**
	* Updates a sum of squares represented in scaled form.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @param scale - `scale`
	* @param sumsq - `sumsq`
	* @returns result
	*/
	( N: number, x: number, stride: number, scale: number, sumsq: number ): Float64Array;

	/**
	* Updates a sum of squares represented in scaled form using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param x - `x`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @param scale - `scale`
	* @param sumsq - `sumsq`
	* @returns result
	*/
	strided( N: number, x: number, stride: number, offset: number, scale: number, sumsq: number ): Float64Array;
}

/**
* Updates a sum of squares represented in scaled form.
*/
declare var zlassq: Routine;


// EXPORTS //

export = zlassq;
