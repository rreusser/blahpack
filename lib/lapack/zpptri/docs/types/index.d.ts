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
* Interface describing `zpptri`.
*/
interface Routine {
	/**
	* Computes the inverse of a complex Hermitian positive definite matrix in packed storage using the Cholesky factorization.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, AP: number ): Float64Array;

	/**
	* Computes the inverse of a complex Hermitian positive definite matrix in packed storage using the Cholesky factorization using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, AP: number, stride: number, offset: number ): Float64Array;
}

/**
* Computes the inverse of a complex Hermitian positive definite matrix in packed storage using the Cholesky factorization.
*/
declare var zpptri: Routine;


// EXPORTS //

export = zpptri;
