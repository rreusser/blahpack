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

import { MatrixTriangle, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zpstf2`.
*/
interface Routine {
	/**
	* Computes the Cholesky factorization with complete pivoting of a complex Hermitian positive semi-definite matrix (unblocked algorithm).
	*
	* @param order - storage layout
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param PIV - `PIV`
	* @param RANK - `RANK`
	* @param tol - `tol`
	* @param WORK - `WORK`
	* @returns result
	*/
	( order: Layout, uplo: MatrixTriangle, N: number, A: Float64Array, LDA: number, PIV: Float64Array, RANK: number, tol: number, WORK: number ): Float64Array;

	/**
	* Computes the Cholesky factorization with complete pivoting of a complex Hermitian positive semi-definite matrix (unblocked algorithm) using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param PIV - `PIV`
	* @param stridePIV - stride of `PIV`
	* @param offsetPIV - starting index for `PIV`
	* @param RANK - `RANK`
	* @param tol - `tol`
	* @param WORK - `WORK`
	* @returns result
	*/
	strided( uplo: MatrixTriangle, N: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, PIV: Float64Array, stridePIV: number, offsetPIV: number, RANK: number, tol: number, WORK: number ): Float64Array;
}

/**
* Computes the Cholesky factorization with complete pivoting of a complex Hermitian positive semi-definite matrix (unblocked algorithm).
*/
declare var zpstf2: Routine;


// EXPORTS //

export = zpstf2;
