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
* Interface describing `dlanv2`.
*/
interface Routine {
	/**
	* Computes the Schur factorization of a real 2-by-2 nonsymmetric matrix in standard form.
	*
	* @param a - `a`
	* @param b - `b`
	* @param c - `c`
	* @param d - `d`
	* @returns result
	*/
	( a: number, b: number, c: number, d: number ): void;

	/**
	* Computes the Schur factorization of a real 2-by-2 nonsymmetric matrix in standard form using alternative indexing semantics.
	*
	* @param A - `A`
	* @param B - `B`
	* @param C - `C`
	* @param D - `D`
	* @returns result
	*/
	strided( A: number, B: number, C: number, D: number ): void;
}

/**
* Computes the Schur factorization of a real 2-by-2 nonsymmetric matrix in standard form.
*/
declare var dlanv2: Routine;


// EXPORTS //

export = dlanv2;
