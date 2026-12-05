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
* Interface describing `dlacon`.
*/
interface Routine {
	/**
	* Estimates the 1-norm of a square real matrix using reverse communication.
	*
	* @param N - number of columns
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param ISGN - `ISGN`
	* @param strideISGN - stride of `ISGN`
	* @param EST - `EST`
	* @param KASE - `KASE`
	* @returns result
	*/
	( N: number, v: Float64Array, strideV: number, x: Float64Array, strideX: number, ISGN: Float64Array, strideISGN: number, EST: number, KASE: number ): void;

	/**
	* Estimates the 1-norm of a square real matrix using reverse communication using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param offsetV - starting index for `V`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param ISGN - `ISGN`
	* @param strideISGN - stride of `ISGN`
	* @param offsetISGN - starting index for `ISGN`
	* @param EST - `EST`
	* @param KASE - `KASE`
	* @returns result
	*/
	strided( N: number, v: Float64Array, strideV: number, offsetV: number, x: Float64Array, strideX: number, offsetX: number, ISGN: Float64Array, strideISGN: number, offsetISGN: number, EST: number, KASE: number ): void;
}

/**
* Estimates the 1-norm of a square real matrix using reverse communication.
*/
declare var dlacon: Routine;


// EXPORTS //

export = dlacon;
