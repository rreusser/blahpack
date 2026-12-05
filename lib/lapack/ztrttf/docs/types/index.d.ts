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

import { MatrixTriangle, Layout } from '@stdlib/types/blas';

/**
* Interface describing `ztrttf`.
*/
interface Routine {
	/**
	* Copies a complex triangular matrix from standard full format (TR) to Rectangular Full Packed format (TF).
	*
	* @param order - storage layout
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param ARF - `ARF`
	* @returns result
	*/
	( order: Layout, transr: string, uplo: MatrixTriangle, N: number, A: Float64Array, LDA: number, ARF: Float64Array ): Float64Array;

	/**
	* Copies a complex triangular matrix from standard full format (TR) to Rectangular Full Packed format (TF) using alternative indexing semantics.
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param ARF - `ARF`
	* @param strideARF - stride of `ARF`
	* @param offsetARF - starting index for `ARF`
	* @returns result
	*/
	strided( transr: string, uplo: MatrixTriangle, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, ARF: Float64Array, strideARF: number, offsetARF: number ): Float64Array;
}

/**
* Copies a complex triangular matrix from standard full format (TR) to Rectangular Full Packed format (TF).
*/
declare var ztrttf: Routine;


// EXPORTS //

export = ztrttf;
