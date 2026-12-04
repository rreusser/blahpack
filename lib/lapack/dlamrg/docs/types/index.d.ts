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
* Interface describing `dlamrg`.
*/
interface Routine {
	/**
	* Merges two sorted integer sublists into a single sorted list.
	*
	* @param n1 - `n1`
	* @param n2 - `n2`
	* @param a - `a`
	* @param strideA - stride of `A`
	* @param dtrd1 - `dtrd1`
	* @param dtrd2 - `dtrd2`
	* @param INDEX - `INDEX`
	* @param strideINDEX - stride of `INDEX`
	* @returns result
	*/
	( n1: number, n2: number, a: Float64Array, strideA: number, dtrd1: number, dtrd2: number, INDEX: Float64Array, strideINDEX: number ): Float64Array;

	/**
	* Merges two sorted integer sublists into a single sorted list using alternative indexing semantics.
	*
	* @param n1 - `n1`
	* @param n2 - `n2`
	* @param a - `a`
	* @param strideA - stride of `A`
	* @param offsetA - starting index for `A`
	* @param dtrd1 - `dtrd1`
	* @param dtrd2 - `dtrd2`
	* @param INDEX - `INDEX`
	* @param strideINDEX - stride of `INDEX`
	* @param offsetINDEX - starting index for `INDEX`
	* @returns result
	*/
	strided( n1: number, n2: number, a: Float64Array, strideA: number, offsetA: number, dtrd1: number, dtrd2: number, INDEX: Float64Array, strideINDEX: number, offsetINDEX: number ): Float64Array;
}

/**
* Merges two sorted integer sublists into a single sorted list.
*/
declare var dlamrg: Routine;


// EXPORTS //

export = dlamrg;
