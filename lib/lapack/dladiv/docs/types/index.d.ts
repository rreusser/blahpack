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
* Interface describing `dladiv`.
*/
interface Routine {
	/**
	* Internal helper: DLADIV2.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @param d - `d`
	* @param out - `out`
	* @returns result
	*/
	( a: number, b: number, c: number, d: number, out: number ): void;

	/**
	* Internal helper: DLADIV2 using alternative indexing semantics.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @param d - `d`
	* @param out - `out`
	* @returns result
	*/
	strided( a: number, b: number, c: number, d: number, out: number ): void;
}

/**
* Internal helper: DLADIV2.
*/
declare var dladiv: Routine;


// EXPORTS //

export = dladiv;
