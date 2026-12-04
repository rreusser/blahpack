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

import { TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zla_gbamv`.
*/
interface Routine {
	/**
	* Performs a matrix-vector operation to calculate error bounds on complex banded matrices
	*
	* @param order - storage layout
	* @param trans - trans
	* @param M - number of rows
	* @param N - number of columns
	* @param kl - kl
	* @param ku - ku
	* @param alpha - scalar constant
	* @param AB - input matrix
	* @param LDAB - leading dimension of `AB`
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param beta - scalar constant
	* @param y - output array
	* @param strideY - stride length for `y`
	* @returns result
	*/
	( order: Layout, trans: TransposeOperation, M: number, N: number, kl: number, ku: number, alpha: number, AB: Float64Array, LDAB: number, x: Float64Array, strideX: number, beta: number, y: Float64Array, strideY: number ): Float64Array;

	/**
	* Performs a matrix-vector operation to calculate error bounds on complex banded matrices, using alternative indexing semantics.
	*
	* @param trans - trans
	* @param M - number of rows
	* @param N - number of columns
	* @param kl - kl
	* @param ku - ku
	* @param alpha - scalar constant
	* @param AB - input matrix
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `X`
	* @param beta - scalar constant
	* @param y - output array
	* @param strideY - stride length for `y`
	* @param offsetY - starting index for `Y`
	* @returns result
	*/
	strided( trans: TransposeOperation, M: number, N: number, kl: number, ku: number, alpha: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, x: Float64Array, strideX: number, offsetX: number, beta: number, y: Float64Array, strideY: number, offsetY: number ): Float64Array;
}

/**
* Performs a matrix-vector operation to calculate error bounds on complex banded matrices
*/
declare var zla_gbamv: Routine;


// EXPORTS //

export = zla_gbamv;
