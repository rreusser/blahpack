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
* Interface describing `ztpttf`.
*/
interface Routine {
	/**
	* Copy a triangular matrix from standard packed format (TP) to rectangular full packed format (RFP), complex version.
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param ARF - `ARF`
	* @returns result
	*/
	( transr: string, uplo: MatrixTriangle, N: number, AP: Float64Array, ARF: Float64Array ): Float64Array;

	/**
	* Copy a triangular matrix from standard packed format (TP) to rectangular full packed format (RFP), complex version using alternative indexing semantics.
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param ARF - `ARF`
	* @param strideARF - stride of `ARF`
	* @param offsetARF - starting index for `ARF`
	* @returns result
	*/
	strided( transr: string, uplo: MatrixTriangle, N: number, AP: Float64Array, strideAP: number, offsetAP: number, ARF: Float64Array, strideARF: number, offsetARF: number ): Float64Array;
}

/**
* Copy a triangular matrix from standard packed format (TP) to rectangular full packed format (RFP), complex version.
*/
declare var ztpttf: Routine;


// EXPORTS //

export = ztpttf;
