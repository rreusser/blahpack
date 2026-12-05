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
* Interface describing `zhptrd`.
*/
interface Routine {
	/**
	* Reduces a complex Hermitian matrix stored in packed form to real symmetric tridiagonal form.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param d - `d`
	* @param e - `e`
	* @param TAU - `TAU`
	* @returns result
	*/
	( uplo: MatrixTriangle, N: number, AP: Float64Array, d: Float64Array, e: Float64Array, TAU: Float64Array ): Float64Array;

	/**
	* Reduces a complex Hermitian matrix stored in packed form to real symmetric tridiagonal form using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param e - `e`
	* @param strideE - stride of `E`
	* @param offsetE - starting index for `E`
	* @param TAU - `TAU`
	* @param strideTAU - stride of `TAU`
	* @param offsetTAU - starting index for `TAU`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, AP: Float64Array, strideAP: number, offsetAP: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number, TAU: Float64Array, strideTAU: number, offsetTAU: number ): Float64Array;
}

/**
* Reduces a complex Hermitian matrix stored in packed form to real symmetric tridiagonal form.
*/
declare var zhptrd: Routine;


// EXPORTS //

export = zhptrd;
