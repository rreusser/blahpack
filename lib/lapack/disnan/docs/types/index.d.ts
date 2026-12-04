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
* Interface describing `disnan`.
*/
interface Routine {
	/**
	* Tests whether a double-precision floating-point number is NaN.
	*
	* @param din - `din`
	* @returns result
	*/
	( din: number ): number;

	/**
	* Tests whether a double-precision floating-point number is NaN using alternative indexing semantics.
	*
	* @param din - `din`
	* @returns result
	*/
	strided( din: number ): number;
}

/**
* Tests whether a double-precision floating-point number is NaN.
*/
declare var disnan: Routine;


// EXPORTS //

export = disnan;
