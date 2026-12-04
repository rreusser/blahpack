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

import { Layout } from '@stdlib/types/blas';

/**
* Interface describing `zlascl2`.
*/
interface Routine {
	/**
	* Perform diagonal scaling on a complex matrix.
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param d - `d`
	* @param X - `X`
	* @param LDX - leading dimension of `X`
	* @returns result
	*/
	( order: Layout, M: number, N: number, d: Float64Array, X: Float64Array, LDX: number ): Float64Array;

	/**
	* Perform diagonal scaling on a complex matrix using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param X - `X`
	* @param strideX1 - stride of `X`
	* @param strideX2 - stride of `X`
	* @param offsetX - starting index for `X`
	* @returns result
	*/
	strided( M: number, N: number, d: Float64Array, strideD: number, offsetD: number, X: Float64Array, strideX1: number, strideX2: number, offsetX: number ): Float64Array;
}

/**
* Perform diagonal scaling on a complex matrix.
*/
declare var zlascl2: Routine;


// EXPORTS //

export = zlascl2;
