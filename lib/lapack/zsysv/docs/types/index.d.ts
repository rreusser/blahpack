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
import { Complex128Array } from '@stdlib/types/array';

/**
* Interface describing `zsysv`.
*/
interface Routine {
	/**
	* Solves a complex symmetric indefinite system of linear equations A * X = B.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param nrhs - number of right-hand sides
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @param WORK - caller-provided workspace (length `>= N` when `N > 0` and `nrhs > 0`); `null` requests internal allocation
	* @param strideWork - stride of `WORK`
	* @returns `info` status code (0 on success; k>0 if D(k-1,k-1) is exactly zero)
	*/
	( uplo: MatrixTriangle, N: number, nrhs: number, A: Complex128Array, LDA: number, IPIV: Int32Array, strideIPIV: number, B: Complex128Array, LDB: number, WORK: Complex128Array | null, strideWork: number ): number;

	/**
	* Solves a complex symmetric indefinite system of linear equations A * X = B using alternative indexing semantics.
	*
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param N - number of columns
	* @param nrhs - number of right-hand sides
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param IPIV - `IPIV`
	* @param strideIPIV - stride of `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param WORK - caller-owned workspace (length `>= N` when `N > 0` and `nrhs > 0`; unused otherwise)
	* @param strideWork - stride of `WORK`
	* @param offsetWork - starting index for `WORK`
	* @returns `info` status code (0 on success; k>0 if D(k-1,k-1) is exactly zero)
	*/
	strided( uplo: MatrixTriangle, N: number, nrhs: number, A: Complex128Array, strideA1: number, strideA2: number, offsetA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, B: Complex128Array, strideB1: number, strideB2: number, offsetB: number, WORK: Complex128Array, strideWork: number, offsetWork: number ): number;
}

/**
* Solves a complex symmetric indefinite system of linear equations A * X = B.
*/
declare var zsysv: Routine;


// EXPORTS //

export = zsysv;
