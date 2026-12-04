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
* Interface describing `dpptri`.
*/
interface Routine {
	/**
	* Computes the inverse of a real symmetric positive definite matrix in packed storage using the Cholesky factorization.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, AP: Float64Array ): Float64Array;

	/**
	* Computes the inverse of a real symmetric positive definite matrix in packed storage using the Cholesky factorization using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, AP: Float64Array, strideAP: number, offsetAP: number ): Float64Array;
}

/**
* Computes the inverse of a real symmetric positive definite matrix in packed storage using the Cholesky factorization.
*/
declare var dpptri: Routine;


// EXPORTS //

export = dpptri;
