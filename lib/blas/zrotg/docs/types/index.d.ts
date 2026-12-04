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
* Interface describing `zrotg`.
*/
interface Routine {
	/**
	* Computes the parameters for a Givens rotation.
	*
	* @param re - `re`
	* @param im - `im`
	* @returns result
	*/
	( re: number, im: number ): void;

	/**
	* Computes the parameters for a Givens rotation using alternative indexing semantics.
	*
	* @param a - `a`
	* @param offsetA - starting index for `A`
	* @param b - `b`
	* @param offsetB - starting index for `B`
	* @param c - `c`
	* @param offsetC - starting index for `C`
	* @param s - `s`
	* @param offsetS - starting index for `S`
	* @returns result
	*/
	strided( a: number, offsetA: number, b: number, offsetB: number, c: number, offsetC: number, s: number, offsetS: number ): void;
}

/**
* Computes the parameters for a Givens rotation.
*/
declare var zrotg: Routine;


// EXPORTS //

export = zrotg;
