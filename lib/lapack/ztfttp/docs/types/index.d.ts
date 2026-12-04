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
* Interface describing `ztfttp`.
*/
interface Routine {
	/**
	* Copy a complex triangular matrix from Rectangular Full Packed (RFP) format to standard packed format (TP).
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param ARF - `ARF`
	* @param AP - `AP`
	* @returns result
	*/
	( transr: string, uplo: MatrixTriangle, N: number, ARF: Float64Array, AP: Float64Array ): Float64Array;

	/**
	* Copy a complex triangular matrix from Rectangular Full Packed (RFP) format to standard packed format (TP) using alternative indexing semantics.
	*
	* @param transr - `transr`
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param ARF - `ARF`
	* @param strideARF - stride of `ARF`
	* @param offsetARF - starting index for `ARF`
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @returns result
	*/
	strided( transr: string, uplo: MatrixTriangle, N: number, ARF: Float64Array, strideARF: number, offsetARF: number, AP: Float64Array, strideAP: number, offsetAP: number ): Float64Array;
}

/**
* Copy a complex triangular matrix from Rectangular Full Packed (RFP) format to standard packed format (TP).
*/
declare var ztfttp: Routine;


// EXPORTS //

export = ztfttp;
