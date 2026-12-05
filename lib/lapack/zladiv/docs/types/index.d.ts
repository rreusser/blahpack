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
* Interface describing `zladiv`.
*/
interface Routine {
	/**
	* Performs complex division: out = X / Y, where X and Y are complex.
	*
	* @param x - `x`
	* @param offsetX - starting index for `X`
	* @param y - `y`
	* @param offsetY - starting index for `Y`
	* @param out - `out`
	* @param offsetOut - starting index for `Out`
	* @returns result
	*/
	( x: number, offsetX: number, y: number, offsetY: number, out: number, offsetOut: number ): number;

	/**
	* Performs complex division: out = X / Y, where X and Y are complex using alternative indexing semantics.
	*
	* @param x - `x`
	* @param offsetX - starting index for `X`
	* @param y - `y`
	* @param offsetY - starting index for `Y`
	* @param out - `out`
	* @param offsetOut - starting index for `Out`
	* @returns result
	*/
	strided( x: number, offsetX: number, y: number, offsetY: number, out: number, offsetOut: number ): number;
}

/**
* Performs complex division: out = X / Y, where X and Y are complex.
*/
declare var zladiv: Routine;


// EXPORTS //

export = zladiv;
