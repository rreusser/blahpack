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
* Interface describing `zlaqsb`.
*/
interface Routine {
	/**
	* Equilibrates a complex Hermitian band matrix using the scaling factors in the vector S.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param KD - `KD`
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @param S - `S`
	* @param strideS - stride of `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, KD: number, AB: Float64Array, LDAB: number, S: Float64Array, strideS: number, scond: number, amax: number ): Float64Array;

	/**
	* Equilibrates a complex Hermitian band matrix using the scaling factors in the vector S using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param kd - `kd`
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param S - `S`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, kd: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, S: Float64Array, strideS: number, offsetS: number, scond: number, amax: number ): Float64Array;
}

/**
* Equilibrates a complex Hermitian band matrix using the scaling factors in the vector S.
*/
declare var zlaqsb: Routine;


// EXPORTS //

export = zlaqsb;
