/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>



/**
* Interface describing `dsesrt`.
*/
interface Routine {
	/**
	* Sorts the values in `x` with a gapped (Shell) insertion sort, optionally applying the same permutation to the columns of a column-major companion matrix `A`.
	*
	* @param which - ordering: `'LM'`, `'SM'`, `'LA'`, or `'SA'`
	* @param apply - whether to apply the sorting permutation to the columns of `A`
	* @param N - number of elements to sort
	* @param x - array whose values determine (and receive) the sort
	* @param strideX - stride length for `x`
	* @param na - number of rows of `A` to permute
	* @param A - companion matrix (column-major) whose columns are permuted alongside `x` when `apply` is `true`
	* @param lda - leading dimension of `A`
	*/
	( which: string, apply: boolean, N: number, x: Float64Array, strideX: number, na: number, A: Float64Array, lda: number ): void;

	/**
	* Sorts the values in `x` with a gapped (Shell) insertion sort, optionally applying the same permutation to the columns of a companion matrix `A`, using alternative indexing semantics.
	*
	* @param which - ordering: `'LM'`, `'SM'`, `'LA'`, or `'SA'`
	* @param apply - whether to apply the sorting permutation to the columns of `A`
	* @param N - number of elements to sort
	* @param x - array whose values determine (and receive) the sort
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `x`
	* @param na - number of rows of `A` to permute
	* @param A - companion matrix whose columns are permuted alongside `x` when `apply` is `true`
	* @param strideA1 - stride of the first (row) dimension of `A`
	* @param strideA2 - stride of the second (column) dimension of `A`
	* @param offsetA - starting index for `A`
	*/
	strided( which: string, apply: boolean, N: number, x: Float64Array, strideX: number, offsetX: number, na: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number ): void;
}

/**
* Sorts eigenvalues and applies the permutation to the columns of a companion matrix for the symmetric Lanczos/Arnoldi iteration.
*/
declare var dsesrt: Routine;


// EXPORTS //

export = dsesrt;
