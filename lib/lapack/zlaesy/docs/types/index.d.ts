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
* Interface describing `zlaesy`.
*/
interface Routine {
	/**
	* Compute the eigenvalues and eigenvectors of a 2-by-2 complex symmetric matrix.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @returns result
	*/
	( a: number, b: number, c: number ): void;

	/**
	* Compute the eigenvalues and eigenvectors of a 2-by-2 complex symmetric matrix using alternative indexing semantics.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @returns result
	*/
	strided( a: number, b: number, c: number ): void;
}

/**
* Compute the eigenvalues and eigenvectors of a 2-by-2 complex symmetric matrix.
*/
declare var zlaesy: Routine;


// EXPORTS //

export = zlaesy;
