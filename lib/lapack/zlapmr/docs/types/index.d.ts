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
* Interface describing `zlapmr`.
*/
interface Routine {
	/**
	* Rearranges the rows of an M-by-N complex matrix X as specified by a permutation vector.
	*
	* @param forwrd - `forwrd`
	* @param M - number of rows
	* @param N - number of columns
	* @param X - `X`
	* @param LDX - leading dimension of `X`
	* @param k - `k`
	* @param strideK - stride of `K`
	* @returns result
	*/
	( forwrd: boolean, M: number, N: number, X: Float64Array, LDX: number, k: Float64Array, strideK: number ): Float64Array;

	/**
	* Rearranges the rows of an M-by-N complex matrix X as specified by a permutation vector using alternative indexing semantics.
	*
	* @param forwrd - `forwrd`
	* @param M - number of rows
	* @param N - number of columns
	* @param X - `X`
	* @param strideX1 - stride of `X`
	* @param strideX2 - stride of `X`
	* @param offsetX - starting index for `X`
	* @param k - `k`
	* @param strideK - stride of `K`
	* @param offsetK - starting index for `K`
	* @returns result
	*/
	strided( forwrd: boolean, M: number, N: number, X: Float64Array, strideX1: number, strideX2: number, offsetX: number, k: Float64Array, strideK: number, offsetK: number ): Float64Array;
}

/**
* Rearranges the rows of an M-by-N complex matrix X as specified by a permutation vector.
*/
declare var zlapmr: Routine;


// EXPORTS //

export = zlapmr;
