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

/// <reference types="@stdlib/types"/>

import { Layout, OperationSide, MatrixTriangle, TransposeOperation, DiagonalType } from '@stdlib/types/blas';

/**
* Interface describing `ztfsm`.
*/
interface Routine {
	/**
	* Solves a matrix equation with a complex triangular matrix in Rectangular Full Packed format.
	*
	* @param order - storage layout
	* @param transr - `transr`
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param diag - specifies whether the matrix is unit triangular
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - `A`
	* @param strideA - stride length for `A`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @returns result
	*/
	( order: Layout, transr: string, side: OperationSide, uplo: MatrixTriangle, trans: TransposeOperation, diag: DiagonalType, M: number, N: number, alpha: number, A: Float64Array, strideA: number, B: Float64Array, LDB: number ): Float64Array;

	/**
	* Solves a matrix equation with a complex triangular matrix in Rectangular Full Packed format using alternative indexing semantics.
	*
	* @param transr - `transr`
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param diag - specifies whether the matrix is unit triangular
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - `A`
	* @param strideA - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @returns result
	*/
	strided( transr: string, side: OperationSide, uplo: MatrixTriangle, trans: TransposeOperation, diag: DiagonalType, M: number, N: number, alpha: number, A: Float64Array, strideA: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number ): Float64Array;
}

/**
* Solves a matrix equation with a complex triangular matrix in Rectangular Full Packed format.
*/
declare var ztfsm: Routine;


// EXPORTS //

export = ztfsm;
