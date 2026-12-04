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
* Interface describing `zhpgst`.
*/
interface Routine {
	/**
	* Reduces a complex Hermitian-definite generalized eigenproblem to standard form, using packed storage.
	*
	* @param itype - `itype`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param BP - `BP`
	* @returns result
	*/
	( itype: number, uplo: MatrixTriangle, N: number, AP: Float64Array, BP: Float64Array ): Float64Array;

	/**
	* Reduces a complex Hermitian-definite generalized eigenproblem to standard form, using packed storage using alternative indexing semantics.
	*
	* @param itype - `itype`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param BP - `BP`
	* @param strideBP - stride of `BP`
	* @param offsetBP - starting index for `BP`
	* @returns result
	*/
	strided( itype: number, uplo: MatrixTriangle, N: number, AP: Float64Array, strideAP: number, offsetAP: number, BP: Float64Array, strideBP: number, offsetBP: number ): Float64Array;
}

/**
* Reduces a complex Hermitian-definite generalized eigenproblem to standard form, using packed storage.
*/
declare var zhpgst: Routine;


// EXPORTS //

export = zhpgst;
