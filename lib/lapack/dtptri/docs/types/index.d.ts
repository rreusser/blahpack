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

import { MatrixTriangle, DiagonalType } from '@stdlib/types/blas';

/**
* Interface describing `dtptri`.
*/
interface Routine {
	/**
	* Computes the inverse of a real upper or lower triangular matrix in packed storage.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param diag - specifies whether the matrix is unit triangular
	* @param N - number of columns
	* @param AP - `AP`
	* @returns result
	*/
	( uplo: MatrixTriangle, diag: DiagonalType, N: number, AP: Float64Array ): Float64Array;

	/**
	* Computes the inverse of a real upper or lower triangular matrix in packed storage using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param diag - specifies whether the matrix is unit triangular
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, diag: DiagonalType, N: number, AP: Float64Array, strideAP: number, offsetAP: number ): Float64Array;
}

/**
* Computes the inverse of a real upper or lower triangular matrix in packed storage.
*/
declare var dtptri: Routine;


// EXPORTS //

export = dtptri;
