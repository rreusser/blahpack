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

import { MatrixTriangle, Layout } from '@stdlib/types/blas';

/**
* Interface describing `dlaset`.
*/
interface Routine {
	/**
	* Initializes an M-by-N matrix A to BETA on the diagonal and ALPHA on the.
	*
	* @param order - storage layout
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param beta - scalar constant
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @returns result
	*/
	( order: Layout, uplo: MatrixTriangle, M: number, N: number, alpha: number, beta: number, A: Float64Array, LDA: number ): Float64Array;

	/**
	* Initializes an M-by-N matrix A to BETA on the diagonal and ALPHA on the using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param M - number of rows
	* @param N - number of columns
	* @param alpha - scalar constant
	* @param beta - scalar constant
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, M: number, N: number, alpha: number, beta: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number ): Float64Array;
}

/**
* Initializes an M-by-N matrix A to BETA on the diagonal and ALPHA on the.
*/
declare var dlaset: Routine;


// EXPORTS //

export = dlaset;
