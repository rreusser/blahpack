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
* Interface describing `dlaisnan`.
*/
interface Routine {
	/**
	* Tests for NaN by comparing two arguments for inequality.
	*
	* @param din1 - `din1`
	* @param din2 - `din2`
	* @returns result
	*/
	( din1: number, din2: number ): number;

	/**
	* Tests for NaN by comparing two arguments for inequality using alternative indexing semantics.
	*
	* @param din1 - `din1`
	* @param din2 - `din2`
	* @returns result
	*/
	strided( din1: number, din2: number ): number;
}

/**
* Tests for NaN by comparing two arguments for inequality.
*/
declare var dlaisnan: Routine;


// EXPORTS //

export = dlaisnan;
