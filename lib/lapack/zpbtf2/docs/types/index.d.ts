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

import { MatrixTriangle, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zpbtf2`.
*/
interface Routine {
	/**
	* Computes the Cholesky factorization of a complex Hermitian positive definite.
	*
	* @param order - storage layout
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param kd - `kd`
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @returns result
	*/
	( order: Layout, uplo: MatrixTriangle, N: number, kd: number, AB: Float64Array, LDAB: number ): Float64Array;

	/**
	* Computes the Cholesky factorization of a complex Hermitian positive definite using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param kd - `kd`
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, kd: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number ): Float64Array;
}

/**
* Computes the Cholesky factorization of a complex Hermitian positive definite.
*/
declare var zpbtf2: Routine;


// EXPORTS //

export = zpbtf2;
