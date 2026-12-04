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
* Interface describing `dlapy3`.
*/
interface Routine {
	/**
	* Computes sqrt(x^2 + y^2 + z^2) safely, avoiding unnecessary overflow.
	*
	* @param x - `x`
	* @param y - `y`
	* @param z - `z`
	* @returns result
	*/
	( x: number, y: number, z: number ): number;

	/**
	* Computes sqrt(x^2 + y^2 + z^2) safely, avoiding unnecessary overflow using alternative indexing semantics.
	*
	* @param x - `x`
	* @param y - `y`
	* @param z - `z`
	* @returns result
	*/
	strided( x: number, y: number, z: number ): number;
}

/**
* Computes sqrt(x^2 + y^2 + z^2) safely, avoiding unnecessary overflow.
*/
declare var dlapy3: Routine;


// EXPORTS //

export = dlapy3;
