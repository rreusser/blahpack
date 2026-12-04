/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>

import { TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zgemm`.
*/
interface Routine {
	/**
	* Perform one of the complex matrix-matrix operations:.
	*
	* @param order - storage layout
	* @param transa - specifies the operation for matrix `A`
	* @param transb - specifies the operation for matrix `B`
	* @param M - number of rows
	* @param N - number of columns
	* @param K - inner dimension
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
	( order: Layout, transa: TransposeOperation, transb: TransposeOperation, M: number, N: number, K: number, alpha: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number, beta: number, C: Float64Array, LDC: number ): Float64Array;

	/**
	* Perform one of the complex matrix-matrix operations: using alternative indexing semantics.
	*
	* @param transa - specifies the operation for matrix `A`
	* @param transb - specifies the operation for matrix `B`
	* @param M - number of rows
	* @param N - number of columns
	* @param K - inner dimension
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
	strided( transa: TransposeOperation, transb: TransposeOperation, M: number, N: number, K: number, alpha: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, beta: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number ): Float64Array;
}

/**
* Perform one of the complex matrix-matrix operations:.
*/
declare var zgemm: Routine;


// EXPORTS //

export = zgemm;
