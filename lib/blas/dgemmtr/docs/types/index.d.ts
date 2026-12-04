/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { TransposeOperation, Layout, MatrixTriangle } from '@stdlib/types/blas';

/**
* Interface describing `dgemmtr`.
*/
interface Routine {
	/**
	* Performs the matrix-matrix operation C := α·op(A)·op(B) + β·C, updating only the upper or lower triangle of `C`.
	*
	* @param order - storage layout
	* @param uplo - specifies whether the upper or lower triangle of `C` is updated
	* @param transa - specifies op(A): `'no-transpose'` or `'transpose'`
	* @param transb - specifies op(B): `'no-transpose'` or `'transpose'`
	* @param N - order of `C`, number of rows of op(A), and number of columns of op(B)
	* @param K - number of columns of op(A) and number of rows of op(B)
	* @param alpha - scalar multiplier for op(A)·op(B)
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param B - input matrix
	* @param LDB - leading dimension of `B`
	* @param beta - scalar multiplier for `C`
	* @param C - input/output matrix (only the `uplo` triangle is accessed)
	* @param LDC - leading dimension of `C`
	* @returns `C`
	*/
	( order: Layout, uplo: MatrixTriangle, transa: TransposeOperation, transb: TransposeOperation, N: number, K: number, alpha: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number, beta: number, C: Float64Array, LDC: number ): Float64Array;

	/**
	* Performs the matrix-matrix operation C := α·op(A)·op(B) + β·C, updating only the upper or lower triangle of `C`, using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangle of `C` is updated
	* @param transa - specifies op(A): `'no-transpose'` or `'transpose'`
	* @param transb - specifies op(B): `'no-transpose'` or `'transpose'`
	* @param N - order of `C`, number of rows of op(A), and number of columns of op(B)
	* @param K - number of columns of op(A) and number of rows of op(B)
	* @param alpha - scalar multiplier for op(A)·op(B)
	* @param A - input matrix
	* @param strideA1 - stride of the first dimension of `A`
	* @param strideA2 - stride of the second dimension of `A`
	* @param offsetA - starting index for `A`
	* @param B - input matrix
	* @param strideB1 - stride of the first dimension of `B`
	* @param strideB2 - stride of the second dimension of `B`
	* @param offsetB - starting index for `B`
	* @param beta - scalar multiplier for `C`
	* @param C - input/output matrix (only the `uplo` triangle is accessed)
	* @param strideC1 - stride of the first dimension of `C`
	* @param strideC2 - stride of the second dimension of `C`
	* @param offsetC - starting index for `C`
	* @returns `C`
	*/
	strided( uplo: MatrixTriangle, transa: TransposeOperation, transb: TransposeOperation, N: number, K: number, alpha: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, beta: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number ): Float64Array;
}

/**
* Performs the matrix-matrix operation C := α·op(A)·op(B) + β·C, updating only the upper or lower triangle of `C`.
*/
declare var dgemmtr: Routine;


// EXPORTS //

export = dgemmtr;
