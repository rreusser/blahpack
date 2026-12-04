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
* Interface describing `dpbequ`.
*/
interface Routine {
	/**
	* Computes row and column scalings intended to equilibrate a symmetric positive definite band matrix and reduce its condition number.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param kd - `kd`
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, kd: number, AB: Float64Array, LDAB: number, s: Float64Array, strideS: number ): Float64Array;

	/**
	* Computes row and column scalings intended to equilibrate a symmetric positive definite band matrix and reduce its condition number using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param kd - `kd`
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, kd: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, s: Float64Array, strideS: number, offsetS: number ): Float64Array;
}

/**
* Computes row and column scalings intended to equilibrate a symmetric positive definite band matrix and reduce its condition number.
*/
declare var dpbequ: Routine;


// EXPORTS //

export = dpbequ;
