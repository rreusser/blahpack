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
* Interface describing `dlas2`.
*/
interface Routine {
	/**
	* Computes the singular values of a 2-by-2 triangular matrix:.
	*
	* @param f - `f`
	* @param g - `g`
	* @param h - `h`
	* @param out - `out`
	* @returns result
	*/
	( f: number, g: number, h: number, out: number ): void;

	/**
	* Computes the singular values of a 2-by-2 triangular matrix: using alternative indexing semantics.
	*
	* @param f - `f`
	* @param g - `g`
	* @param h - `h`
	* @param out - `out`
	* @returns result
	*/
	strided( f: number, g: number, h: number, out: number ): void;
}

/**
* Computes the singular values of a 2-by-2 triangular matrix:.
*/
declare var dlas2: Routine;


// EXPORTS //

export = dlas2;
