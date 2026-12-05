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
* Interface describing `dlaqr1`.
*/
interface Routine {
	/**
	* Sets a scalar multiple of the first column of the product.
	*
	* @param N - number of columns
	* @param H - `H`
	* @param LDH - leading dimension of `H`
	* @param sr1 - `sr1`
	* @param si1 - `si1`
	* @param sr2 - `sr2`
	* @param si2 - `si2`
	* @param v - `v`
	* @param strideV - stride of `V`
	* @returns result
	*/
	( N: number, H: Float64Array, LDH: number, sr1: number, si1: number, sr2: number, si2: number, v: Float64Array, strideV: number ): Float64Array;

	/**
	* Sets a scalar multiple of the first column of the product using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param H - `H`
	* @param strideH1 - stride of `H`
	* @param strideH2 - stride of `H`
	* @param offsetH - starting index for `H`
	* @param sr1 - `sr1`
	* @param si1 - `si1`
	* @param sr2 - `sr2`
	* @param si2 - `si2`
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param offsetV - starting index for `V`
	* @returns result
	*/
	strided( N: number, H: Float64Array, strideH1: number, strideH2: number, offsetH: number, sr1: number, si1: number, sr2: number, si2: number, v: Float64Array, strideV: number, offsetV: number ): Float64Array;
}

/**
* Sets a scalar multiple of the first column of the product.
*/
declare var dlaqr1: Routine;


// EXPORTS //

export = dlaqr1;
