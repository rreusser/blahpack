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

import { MatrixTriangle } from '@stdlib/types/blas';

/**
* Interface describing `dpftri`.
*/
interface Routine {
	/**
	* Computes the inverse of A real symmetric positive definite matrix in Rectangular Full Packed format.
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @returns result
	*/
	( transr: string, uplo: MatrixTriangle, N: number, A: Float64Array ): Float64Array;

	/**
	* Computes the inverse of A real symmetric positive definite matrix in Rectangular Full Packed format using alternative indexing semantics.
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param strideA - stride of `A`
	* @param offsetA - starting index for `A`
	* @returns result
	*/
	strided( transr: string, uplo: MatrixTriangle, N: number, A: Float64Array, strideA: number, offsetA: number ): Float64Array;
}

/**
* Computes the inverse of A real symmetric positive definite matrix in Rectangular Full Packed format.
*/
declare var dpftri: Routine;


// EXPORTS //

export = dpftri;
