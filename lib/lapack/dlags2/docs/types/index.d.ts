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
* Interface describing `dlags2`.
*/
interface Routine {
	/**
	* Computes 2-by-2 orthogonal matrices U, V, and Q, such that if UPPER is true:.
	*
	* @param upper - `upper`
	* @param a1 - `a1`
	* @param a2 - `a2`
	* @param a3 - `a3`
	* @param b1 - `b1`
	* @param b2 - `b2`
	* @param b3 - `b3`
	* @returns result
	*/
	( upper: boolean, a1: number, a2: number, a3: number, b1: number, b2: number, b3: number ): void;

	/**
	* Computes 2-by-2 orthogonal matrices U, V, and Q, such that if UPPER is true: using alternative indexing semantics.
	*
	* @param upper - `upper`
	* @param a1 - `a1`
	* @param a2 - `a2`
	* @param a3 - `a3`
	* @param b1 - `b1`
	* @param b2 - `b2`
	* @param b3 - `b3`
	* @param csu - `csu`
	* @param snu - `snu`
	* @param csv - `csv`
	* @param snv - `snv`
	* @param csq - `csq`
	* @param snq - `snq`
	* @returns result
	*/
	strided( upper: boolean, a1: number, a2: number, a3: number, b1: number, b2: number, b3: number, csu: number, snu: number, csv: number, snv: number, csq: number, snq: number ): void;
}

/**
* Computes 2-by-2 orthogonal matrices U, V, and Q, such that if UPPER is true:.
*/
declare var dlags2: Routine;


// EXPORTS //

export = dlags2;
