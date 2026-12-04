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
* Interface describing `dlacn2`.
*/
interface Routine {
	/**
	* Estimates the 1-norm of a square matrix using reverse communication.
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
	* @param ISAVE - `ISAVE`
	* @param strideISAVE - stride of `ISAVE`
	* @returns result
	*/
	( N: number, v: Float64Array, strideV: number, x: Float64Array, strideX: number, ISGN: Float64Array, strideISGN: number, EST: number, KASE: number, ISAVE: Float64Array, strideISAVE: number ): Float64Array;

	/**
	* Estimates the 1-norm of a square matrix using reverse communication using alternative indexing semantics.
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
	* @param ISAVE - `ISAVE`
	* @param strideISAVE - stride of `ISAVE`
	* @param offsetISAVE - starting index for `ISAVE`
	* @returns result
	*/
	strided( N: number, v: Float64Array, strideV: number, offsetV: number, x: Float64Array, strideX: number, offsetX: number, ISGN: Float64Array, strideISGN: number, offsetISGN: number, EST: number, KASE: number, ISAVE: Float64Array, strideISAVE: number, offsetISAVE: number ): Float64Array;
}

/**
* Estimates the 1-norm of a square matrix using reverse communication.
*/
declare var dlacn2: Routine;


// EXPORTS //

export = dlacn2;
