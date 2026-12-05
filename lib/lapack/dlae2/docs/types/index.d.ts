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
* Interface describing `dlae2`.
*/
interface Routine {
	/**
	* Computes the eigenvalues of a 2-by-2 symmetric matrix.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @returns result
	*/
	( a: number, b: number, c: number ): void;

	/**
	* Computes the eigenvalues of a 2-by-2 symmetric matrix using alternative indexing semantics.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @returns result
	*/
	strided( a: number, b: number, c: number ): void;
}

/**
* Computes the eigenvalues of a 2-by-2 symmetric matrix.
*/
declare var dlae2: Routine;


// EXPORTS //

export = dlae2;
