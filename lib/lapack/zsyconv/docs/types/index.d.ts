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

import { MatrixTriangle } from '@stdlib/types/blas';

/**
* Interface describing `zsyconv`.
*/
interface Routine {
	/**
	* Converts a complex symmetric matrix given by `zsytrf` (Bunch-Kaufman.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param way - `way`
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param E - `E`
	* @param strideE - stride of `E`
	* @returns result
	*/
	( uplo: MatrixTriangle, way: string, N: number, A: Float64Array, LDA: number, IPIV: Int32Array, strideIPIV: number, E: Float64Array, strideE: number ): Float64Array;

	/**
	* Converts a complex symmetric matrix given by `zsytrf` (Bunch-Kaufman using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param way - `way`
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param E - `E`
	* @param strideE - stride of `E`
	* @param offsetE - starting index for `E`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, way: string, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, E: Float64Array, strideE: number, offsetE: number ): Float64Array;
}

/**
* Converts a complex symmetric matrix given by `zsytrf` (Bunch-Kaufman.
*/
declare var zsyconv: Routine;


// EXPORTS //

export = zsyconv;
