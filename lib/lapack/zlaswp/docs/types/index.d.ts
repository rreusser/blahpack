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
* Interface describing `zlaswp`.
*/
interface Routine {
	/**
	* Performs a series of row interchanges on a complex double-precision matrix `A`.
	*
	* @param order - storage layout
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param k1 - `k1`
	* @param k2 - `k2`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param incx - `incx`
	* @returns result
	*/
	( order: Layout, N: number, A: Float64Array, LDA: number, k1: number, k2: number, IPIV: Int32Array, strideIPIV: number, incx: number ): any;

	/**
	* Performs a series of row interchanges on a complex double-precision matrix `A` using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param k1 - `k1`
	* @param k2 - `k2`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param incx - `incx`
	* @returns result
	*/
	strided( N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, k1: number, k2: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, incx: number ): any;
}

/**
* Performs a series of row interchanges on a complex double-precision matrix `A`.
*/
declare var zlaswp: Routine;


// EXPORTS //

export = zlaswp;
