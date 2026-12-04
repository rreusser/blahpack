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
* Interface describing `zlaqhe`.
*/
interface Routine {
	/**
	* Equilibrates a Hermitian matrix A using the scaling factors in the vector S.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, A: Float64Array, LDA: number, s: Float64Array, strideS: number, scond: number, amax: number ): Float64Array;

	/**
	* Equilibrates a Hermitian matrix A using the scaling factors in the vector S using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @param equed - `equed`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, s: Float64Array, strideS: number, offsetS: number, scond: number, amax: number, equed: string ): Float64Array;
}

/**
* Equilibrates a Hermitian matrix A using the scaling factors in the vector S.
*/
declare var zlaqhe: Routine;


// EXPORTS //

export = zlaqhe;
