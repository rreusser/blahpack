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

import { MatrixTriangle, DiagonalType } from '@stdlib/types/blas';

/**
* Interface describing `ztptri`.
*/
interface Routine {
	/**
	* Computes the inverse of a complex triangular matrix in packed storage.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param diag - specifies whether the matrix is unit triangular
	* @param N - number of columns
	* @param AP - `AP`
	* @returns result
	*/
	( uplo: MatrixTriangle, diag: DiagonalType, N: number, AP: number ): Float64Array;

	/**
	* Computes the inverse of a complex triangular matrix in packed storage using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param diag - specifies whether the matrix is unit triangular
	* @param N - number of columns
	* @param AP - `AP`
	* @param stride - stride of ``
	* @param offset - starting index for ``
	* @returns result
	*/
	strided( uplo: MatrixTriangle, diag: DiagonalType, N: number, AP: number, stride: number, offset: number ): Float64Array;
}

/**
* Computes the inverse of a complex triangular matrix in packed storage.
*/
declare var ztptri: Routine;


// EXPORTS //

export = ztptri;
