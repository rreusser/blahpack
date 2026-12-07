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
* Interface describing `dlasv2`.
*/
interface Routine {
	/**
	* Computes the singular value decomposition of a 2-by-2 triangular matrix.
	*
	* @param f - `f`
	* @param g - `g`
	* @param h - `h`
	* @returns result
	*/
	( f: number, g: number, h: number ): void;

	/**
	* Computes the singular value decomposition of a 2-by-2 triangular matrix using alternative indexing semantics.
	*
	* @param f - `f`
	* @param g - `g`
	* @param h - `h`
	* @returns result
	*/
	strided( f: number, g: number, h: number ): void;
}

/**
* Computes the singular value decomposition of a 2-by-2 triangular matrix.
*/
declare var dlasv2: Routine;


// EXPORTS //

export = dlasv2;
