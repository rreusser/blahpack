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

import { Layout, MatrixTriangle, TransposeOperation } from '@stdlib/types/blas';
import { Complex128 } from '@stdlib/types/complex';
import Complex128Array = require( '@stdlib/array/complex128' );

/**
* Interface describing `zgemmtr`.
*/
interface Routine {
	/**
	* Performs the matrix-matrix operation `C := α·op(A)·op(B) + β·C`, updating only the upper or lower triangular part of the N-by-N matrix `C`.
	*
	* @param order - storage layout
	* @param uplo - triangle of `C` to update
	* @param transa - specifies `op(A)`
	* @param transb - specifies `op(B)`
	* @param N - order of `C`
	* @param K - columns of `op(A)` and rows of `op(B)`
	* @param alpha - complex scalar multiplying `op(A)·op(B)`
	* @param A - complex input matrix
	* @param LDA - leading dimension of `A`
	* @param B - complex input matrix
	* @param LDB - leading dimension of `B`
	* @param beta - complex scalar multiplying `C`
	* @param C - complex input/output matrix
	* @param LDC - leading dimension of `C`
	* @returns `C`
	*/
	( order: Layout, uplo: MatrixTriangle, transa: TransposeOperation, transb: TransposeOperation, N: number, K: number, alpha: Complex128, A: Complex128Array, LDA: number, B: Complex128Array, LDB: number, beta: Complex128, C: Complex128Array, LDC: number ): Complex128Array;

	/**
	* Performs the matrix-matrix operation `C := α·op(A)·op(B) + β·C`, updating only the upper or lower triangular part of the N-by-N matrix `C`, using alternative indexing semantics.
	*
	* @param uplo - triangle of `C` to update
	* @param transa - specifies `op(A)`
	* @param transb - specifies `op(B)`
	* @param N - order of `C`
	* @param K - columns of `op(A)` and rows of `op(B)`
	* @param alpha - complex scalar multiplying `op(A)·op(B)`
	* @param A - complex input matrix
	* @param strideA1 - stride of the first dimension of `A`
	* @param strideA2 - stride of the second dimension of `A`
	* @param offsetA - starting index for `A`
	* @param B - complex input matrix
	* @param strideB1 - stride of the first dimension of `B`
	* @param strideB2 - stride of the second dimension of `B`
	* @param offsetB - starting index for `B`
	* @param beta - complex scalar multiplying `C`
	* @param C - complex input/output matrix
	* @param strideC1 - stride of the first dimension of `C`
	* @param strideC2 - stride of the second dimension of `C`
	* @param offsetC - starting index for `C`
	* @returns `C`
	*/
	strided( uplo: MatrixTriangle, transa: TransposeOperation, transb: TransposeOperation, N: number, K: number, alpha: Complex128, A: Complex128Array, strideA1: number, strideA2: number, offsetA: number, B: Complex128Array, strideB1: number, strideB2: number, offsetB: number, beta: Complex128, C: Complex128Array, strideC1: number, strideC2: number, offsetC: number ): Complex128Array;
}

/**
* Performs the matrix-matrix operation `C := α·op(A)·op(B) + β·C`, updating only the upper or lower triangular part of `C`.
*/
declare var zgemmtr: Routine;


// EXPORTS //

export = zgemmtr;
