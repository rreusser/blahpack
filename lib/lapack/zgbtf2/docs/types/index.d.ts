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
* Interface describing `zgbtf2`.
*/
interface Routine {
	/**
	* Computes an LU factorization of a complex M-by-N band matrix A using partial.
	*
	* @param order - storage layout
	* @param M - number of rows
	* @param N - number of columns
	* @param kl - number of subdiagonals
	* @param ku - number of superdiagonals
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @returns result
	*/
	( order: Layout, M: number, N: number, kl: number, ku: number, AB: Float64Array, LDAB: number, IPIV: Int32Array, strideIPIV: number ): Float64Array;

	/**
	* Computes an LU factorization of a complex M-by-N band matrix A using partial using alternative indexing semantics.
	*
	* @param M - number of rows
	* @param N - number of columns
	* @param kl - number of subdiagonals
	* @param ku - number of superdiagonals
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @returns result
	*/
	strided( M: number, N: number, kl: number, ku: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number ): Float64Array;
}

/**
* Computes an LU factorization of a complex M-by-N band matrix A using partial.
*/
declare var zgbtf2: Routine;


// EXPORTS //

export = zgbtf2;
