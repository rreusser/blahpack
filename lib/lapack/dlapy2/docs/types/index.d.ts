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
* Interface describing `dlapy2`.
*/
interface Routine {
	/**
	* Returns sqrt(x**2 + y**2), taking care not to cause unnecessary.
	*
	* @param x - `x`
	* @param y - `y`
	* @returns result
	*/
	( x: number, y: number ): number;

	/**
	* Returns sqrt(x**2 + y**2), taking care not to cause unnecessary using alternative indexing semantics.
	*
	* @param x - `x`
	* @param y - `y`
	* @returns result
	*/
	strided( x: number, y: number ): number;
}

/**
* Returns sqrt(x**2 + y**2), taking care not to cause unnecessary.
*/
declare var dlapy2: Routine;


// EXPORTS //

export = dlapy2;
