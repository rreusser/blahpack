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
* Interface describing `zlacn2`.
*/
interface Routine {
	/**
	* Estimates the 1-norm of a square complex matrix A using reverse communication.
	*
	* @param N - number of columns
	* @param V - `V`
	* @param strideV - stride of `V`
	* @param X - `X`
	* @param strideX - stride of `X`
	* @param EST - `EST`
	* @param KASE - `KASE`
	* @param ISAVE - `ISAVE`
	* @param strideISAVE - stride of `ISAVE`
	* @returns result
	*/
	( N: number, V: Float64Array, strideV: number, X: Float64Array, strideX: number, EST: number, KASE: number, ISAVE: Float64Array, strideISAVE: number ): Float64Array;

	/**
	* Estimates the 1-norm of a square complex matrix A using reverse communication using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param V - `V`
	* @param strideV - stride of `V`
	* @param offsetV - starting index for `V`
	* @param X - `X`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param EST - `EST`
	* @param KASE - `KASE`
	* @param ISAVE - `ISAVE`
	* @param strideISAVE - stride of `ISAVE`
	* @param offsetISAVE - starting index for `ISAVE`
	* @returns result
	*/
	strided( N: number, V: Float64Array, strideV: number, offsetV: number, X: Float64Array, strideX: number, offsetX: number, EST: number, KASE: number, ISAVE: Float64Array, strideISAVE: number, offsetISAVE: number ): Float64Array;
}

/**
* Estimates the 1-norm of a square complex matrix A using reverse communication.
*/
declare var zlacn2: Routine;


// EXPORTS //

export = zlacn2;
