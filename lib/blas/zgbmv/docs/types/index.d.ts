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

import { TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zgbmv`.
*/
interface Routine {
	/**
	* Performs one of the matrix-vector operations `y := alpha*op(A)*x + beta*y`.
	*
	* @param order - storage layout
	* @param trans - specifies whether the matrix should be transposed
	* @param M - number of rows
	* @param N - number of columns
	* @param kl - number of subdiagonals
	* @param ku - number of superdiagonals
	* @param alpha - scalar constant
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param beta - scalar constant
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @returns result
	*/
	( order: Layout, trans: TransposeOperation, M: number, N: number, kl: number, ku: number, alpha: number, A: Float64Array, LDA: number, x: Float64Array, strideX: number, beta: number, y: Float64Array, strideY: number ): Float64Array;

	/**
	* Performs one of the matrix-vector operations `y := alpha*op(A)*x + beta*y` using alternative indexing semantics.
	*
	* @param trans - specifies whether the matrix should be transposed
	* @param M - number of rows
	* @param N - number of columns
	* @param kl - number of subdiagonals
	* @param ku - number of superdiagonals
	* @param alpha - scalar constant
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param x - `x`
	* @param strideX - stride of `X`
	* @param offsetX - starting index for `X`
	* @param beta - scalar constant
	* @param y - `y`
	* @param strideY - stride of `Y`
	* @param offsetY - starting index for `Y`
	* @returns result
	*/
	strided( trans: TransposeOperation, M: number, N: number, kl: number, ku: number, alpha: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, x: Float64Array, strideX: number, offsetX: number, beta: number, y: Float64Array, strideY: number, offsetY: number ): Float64Array;
}

/**
* Performs one of the matrix-vector operations `y := alpha*op(A)*x + beta*y`.
*/
declare var zgbmv: Routine;


// EXPORTS //

export = zgbmv;
