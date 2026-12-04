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
* Interface describing `zlaqsp`.
*/
interface Routine {
	/**
	* Equilibrates a complex symmetric matrix A in packed storage using the scaling factors in the vector S.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param S - `S`
	* @param strideS - stride of `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, AP: Float64Array, S: Float64Array, strideS: number, scond: number, amax: number ): Float64Array;

	/**
	* Equilibrates a complex symmetric matrix A in packed storage using the scaling factors in the vector S using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param S - `S`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @param scond - `scond`
	* @param amax - `amax`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, AP: Float64Array, strideAP: number, offsetAP: number, S: Float64Array, strideS: number, offsetS: number, scond: number, amax: number ): Float64Array;
}

/**
* Equilibrates a complex symmetric matrix A in packed storage using the scaling factors in the vector S.
*/
declare var zlaqsp: Routine;


// EXPORTS //

export = zlaqsp;
