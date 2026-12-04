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
* Interface describing `zsyswapr`.
*/
interface Routine {
	/**
	* Applies an elementary permutation to a complex symmetric matrix
	*
	* @param order - storage layout
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param i1 - i1
	* @param i2 - i2
	* @returns result
	*/
	( order: Layout, uplo: string, N: number, A: Float64Array, LDA: number, i1: number, i2: number ): Float64Array;

	/**
	* Applies an elementary permutation to a complex symmetric matrix, using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param i1 - i1
	* @param i2 - i2
	* @returns result
	*/
	strided( uplo: string, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, i1: number, i2: number ): Float64Array;
}

/**
* Applies an elementary permutation to a complex symmetric matrix
*/
declare var zsyswapr: Routine;


// EXPORTS //

export = zsyswapr;
