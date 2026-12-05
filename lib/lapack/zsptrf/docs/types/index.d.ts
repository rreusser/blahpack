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
* Interface describing `zsptrf`.
*/
interface Routine {
	/**
	* Computes the Bunch-Kaufman factorization of a complex symmetric matrix in packed storage.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param IPIV - `IPIV`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, AP: Float64Array, IPIV: Int32Array ): Float64Array;

	/**
	* Computes the Bunch-Kaufman factorization of a complex symmetric matrix in packed storage using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, AP: Float64Array, strideAP: number, offsetAP: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number ): Float64Array;
}

/**
* Computes the Bunch-Kaufman factorization of a complex symmetric matrix in packed storage.
*/
declare var zsptrf: Routine;


// EXPORTS //

export = zsptrf;
