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
* Interface describing `dgesv`.
*/
interface Routine {
	/**
	* Computes the solution to a real system of linear equations `A * X = B`,
	* where `A` is an N-by-N matrix and `X` and `B` are N-by-NRHS matrices.
	*
	* @param order - storage layout
	* @param N - order of matrix A
	* @param nrhs - number of right-hand sides
	* @param A - input/output matrix; on exit, L and U factors
	* @param LDA - leading dimension of `A`
	* @param IPIV - output pivot indices (0-based)
	* @param strideIPIV - stride of `IPIV`
	* @param B - input/output matrix; on exit, the solution X
	* @param LDB - leading dimension of `B`
	* @returns status code (0 = success)
	*/
	( order: Layout, N: number, nrhs: number, A: Float64Array, LDA: number, IPIV: Int32Array, strideIPIV: number, B: Float64Array, LDB: number ): number;

	/**
	* Computes the solution to a real system of linear equations `A * X = B`,
	* using alternative indexing semantics.
	*
	* @param N - order of matrix A
	* @param nrhs - number of right-hand sides
	* @param A - input/output matrix; on exit, L and U factors
	* @param strideA1 - stride of the first dimension of `A`
	* @param strideA2 - stride of the second dimension of `A`
	* @param offsetA - starting index for `A`
	* @param IPIV - output pivot indices (0-based)
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param B - input/output matrix; on exit, the solution X
	* @param strideB1 - stride of the first dimension of `B`
	* @param strideB2 - stride of the second dimension of `B`
	* @param offsetB - starting index for `B`
	* @returns status code (0 = success)
	*/
	strided( N: number, nrhs: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number ): number;
}

/**
* Computes the solution to a real system of linear equations `A * X = B`,
* where `A` is an N-by-N matrix and `X` and `B` are N-by-NRHS matrices.
*/
declare var dgesv: Routine;


// EXPORTS //

export = dgesv;
