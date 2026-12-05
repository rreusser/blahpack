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

import { OperationSide, MatrixTriangle, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zsymm`.
*/
interface Routine {
	/**
	* Performs the symmetric matrix-matrix operation `C := α*A*B + β*C` or `C := α*B*A + β*C` where α and β are complex scalars, A is a symmetric matrix, and B and C are M-by-N matrices.
	*
	* @param order - storage layout
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @param beta - scalar constant
	* @param C - `C`
	* @param LDC - leading dimension of `C`
	* @returns result
	*/
	( order: Layout, side: OperationSide, uplo: MatrixTriangle, M: number, N: number, alpha: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number, beta: number, C: Float64Array, LDC: number ): Float64Array;

	/**
	* Performs the symmetric matrix-matrix operation `C := α*A*B + β*C` or `C := α*B*A + β*C` where α and β are complex scalars, A is a symmetric matrix, and B and C are M-by-N matrices using alternative indexing semantics.
	*
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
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
	* @param beta - scalar constant
	* @param C - `C`
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @returns result
	*/
	strided( side: OperationSide, uplo: MatrixTriangle, M: number, N: number, alpha: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, beta: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number ): Float64Array;
}

/**
* Performs the symmetric matrix-matrix operation `C := α*A*B + β*C` or `C := α*B*A + β*C` where α and β are complex scalars, A is a symmetric matrix, and B and C are M-by-N matrices.
*/
declare var zsymm: Routine;


// EXPORTS //

export = zsymm;
