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

/// <reference types="@stdlib/types"/>

import { Layout } from '@stdlib/types/blas';

/**
* Interface describing `dsytrfRk`.
*/
interface Routine {
	/**
	* Computes the bounded Bunch-Kaufman (rook) factorization of a real symmetric indefinite matrix in `_rk` storage format.
	*
	* @param order - storage layout
	* @param uplo - specifies which triangle of `A` is referenced
	* @param N - order of the matrix `A`
	* @param A - input/output symmetric matrix
	* @param LDA - leading dimension of `A`
	* @param e - output vector containing the off-diagonal entries of `D`
	* @param strideE - stride length for `e`
	* @param IPIV - output pivot index array
	* @param strideIPIV - stride length for `IPIV`
	* @returns `info` integer (0 on success; k>0 if D(k,k) is exactly zero)
	*/
	( order: Layout, uplo: string, N: number, A: Float64Array, LDA: number, e: Float64Array, strideE: number, IPIV: Int32Array, strideIPIV: number, WORK: Float64Array | null, strideWork: number ): number;

	/**
	* Computes the bounded Bunch-Kaufman (rook) factorization of a real symmetric indefinite matrix in `_rk` storage format, using alternative indexing semantics.
	*
	* @param uplo - specifies which triangle of `A` is referenced
	* @param N - order of the matrix `A`
	* @param A - input/output symmetric matrix
	* @param strideA1 - stride of dimension 1 of `A`
	* @param strideA2 - stride of dimension 2 of `A`
	* @param offsetA - starting index for `A`
	* @param e - output vector containing the off-diagonal entries of `D`
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `e`
	* @param IPIV - output pivot index array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @returns `info` integer (0 on success; k>0 if D(k,k) is exactly zero)
	*/
	strided( uplo: string, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, e: Float64Array, strideE: number, offsetE: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, WORK: Float64Array, strideWork: number, offsetWork: number ): number;
}

/**
* Computes the bounded Bunch-Kaufman (rook) factorization of a real symmetric indefinite matrix in `_rk` storage format (blocked algorithm).
*/
declare var dsytrfRk: Routine;


// EXPORTS //

export = dsytrfRk;
