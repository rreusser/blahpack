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

import { TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `dla_geamv`.
*/
interface Routine {
	/**
	* Computes a matrix-vector product using a general matrix to calculate error bounds
	*
	* @param order - storage layout
	* @param trans - trans
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param beta - scalar constant
	* @param y - output array
	* @param strideY - stride length for `y`
	* @returns result
	*/
	( order: Layout, trans: TransposeOperation, M: number, N: number, alpha: number, A: Float64Array, LDA: number, x: Float64Array, strideX: number, beta: number, y: Float64Array, strideY: number ): Float64Array;

	/**
	* Computes a matrix-vector product using a general matrix to calculate error bounds, using alternative indexing semantics.
	*
	* @param trans - trans
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `X`
	* @param beta - scalar constant
	* @param y - output array
	* @param strideY - stride length for `y`
	* @param offsetY - starting index for `Y`
	* @returns result
	*/
	strided( trans: TransposeOperation, M: number, N: number, alpha: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, x: Float64Array, strideX: number, offsetX: number, beta: number, y: Float64Array, strideY: number, offsetY: number ): Float64Array;
}

/**
* Computes a matrix-vector product using a general matrix to calculate error bounds
*/
declare var dla_geamv: Routine;


// EXPORTS //

export = dla_geamv;
