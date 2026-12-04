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
* Interface describing `zggrqf`.
*/
interface Routine {
	/**
	* Computes a generalized RQ factorization of an M-by-N complex matrix A and a P-by-N complex matrix B.
	*
	* @param M - number of rows
	* @param p - `p`
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param TAUA - `TAUA`
	* @param strideTAUA - stride of `TAUA`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @param TAUB - `TAUB`
	* @param strideTAUB - stride of `TAUB`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @returns result
	*/
	( M: number, p: number, N: number, A: Float64Array, LDA: number, TAUA: Float64Array, strideTAUA: number, B: Float64Array, LDB: number, TAUB: Float64Array, strideTAUB: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Computes a generalized RQ factorization of an M-by-N complex matrix A and a P-by-N complex matrix B using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param p - `p`
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param TAUA - `TAUA`
	* @param strideTAUA - stride of `TAUA`
	* @param offsetTAUA - starting index for `TAUA`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param TAUB - `TAUB`
	* @param strideTAUB - stride of `TAUB`
	* @param offsetTAUB - starting index for `TAUB`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( M: number, p: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, TAUA: Float64Array, strideTAUA: number, offsetTAUA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, TAUB: Float64Array, strideTAUB: number, offsetTAUB: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Computes a generalized RQ factorization of an M-by-N complex matrix A and a P-by-N complex matrix B.
*/
declare var zggrqf: Routine;


// EXPORTS //

export = zggrqf;
