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

import { Layout } from '@stdlib/types/blas';
import { Complex128Array } from '@stdlib/types/array';

/**
* Interface describing `zsytrf_rk`.
*/
interface Routine {
	/**
	* Computes the factorization of a complex symmetric indefinite matrix using the bounded Bunch-Kaufman (rook) diagonal pivoting method (blocked algorithm).
	*
	* @param order - storage layout
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param WORK - caller-provided workspace (`null` requests internal allocation)
	* @param strideWork - stride length for `WORK`
	* @returns `info` (0 on success; k>0 if `D(k,k)` is exactly zero)
	*/
	( order: Layout, uplo: string, N: number, A: Complex128Array, LDA: number, e: Complex128Array, strideE: number, IPIV: Int32Array, strideIPIV: number, WORK: Complex128Array | null, strideWork: number ): number;

	/**
	* Computes the factorization of a complex symmetric indefinite matrix using the bounded Bunch-Kaufman (rook) diagonal pivoting method (blocked algorithm)., using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `E`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param WORK - caller-owned workspace
	* @param strideWork - stride length for `WORK`
	* @param offsetWork - starting index for `WORK`
	* @returns `info` (0 on success; k>0 if `D(k,k)` is exactly zero)
	*/
	strided( uplo: string, N: number, A: Complex128Array, strideA1: number, strideA2: number, offsetA: number, e: Complex128Array, strideE: number, offsetE: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, WORK: Complex128Array, strideWork: number, offsetWork: number ): number;
}

/**
* Computes the factorization of a complex symmetric indefinite matrix using the bounded Bunch-Kaufman (rook) diagonal pivoting method (blocked algorithm).
*/
declare var zsytrf_rk: Routine;


// EXPORTS //

export = zsytrf_rk;
