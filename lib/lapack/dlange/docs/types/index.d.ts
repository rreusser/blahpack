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
* Interface describing `dlange`.
*/
interface Routine {
	/**
	* Computes the value of the one norm, Frobenius norm, infinity norm, or largest absolute value of a real matrix.
	*
	* @param order - storage layout
	* @param norm - `norm`
	* @param M - number of rows
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param WORK - `WORK`
	* @returns result
	*/
	( order: Layout, norm: string, M: number, N: number, A: Float64Array, LDA: number, WORK: Float64Array ): number;

	/**
	* Computes the value of the one norm, Frobenius norm, infinity norm, or largest absolute value of a real matrix using alternative indexing semantics.
	*
	* @param norm - `norm`
	* @param M - number of rows
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( norm: string, M: number, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): number;
}

/**
* Computes the value of the one norm, Frobenius norm, infinity norm, or largest absolute value of a real matrix.
*/
declare var dlange: Routine;


// EXPORTS //

export = dlange;
