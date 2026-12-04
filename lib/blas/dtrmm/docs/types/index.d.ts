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

import { OperationSide, MatrixTriangle, TransposeOperation, DiagonalType, Layout } from '@stdlib/types/blas';

/**
* Interface describing `dtrmm`.
*/
interface Routine {
	/**
	* Performs one of the matrix-matrix operations.
	*
	* @param order - storage layout
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param transa - specifies the operation for matrix `A`
	* @param diag - specifies whether the matrix is unit triangular
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @returns result
	*/
	( order: Layout, side: OperationSide, uplo: MatrixTriangle, transa: TransposeOperation, diag: DiagonalType, M: number, N: number, alpha: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number ): Float64Array;

	/**
	* Performs one of the matrix-matrix operations using alternative indexing semantics.
	*
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param transa - specifies the operation for matrix `A`
	* @param diag - specifies whether the matrix is unit triangular
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @returns result
	*/
	strided( side: OperationSide, uplo: MatrixTriangle, transa: TransposeOperation, diag: DiagonalType, M: number, N: number, alpha: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number ): Float64Array;
}

/**
* Performs one of the matrix-matrix operations.
*/
declare var dtrmm: Routine;


// EXPORTS //

export = dtrmm;
