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
* Interface describing `zsytrf_aa`.
*/
interface Routine {
	/**
	* Computes the factorization of a complex symmetric matrix using Aasen's algorithm (blocked)
	*
	* @param order - storage layout
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param IPIV - input array
	* @param WORK - caller-provided workspace (`null` requests internal allocation)
	* @param strideWork - stride length for `WORK`
	* @returns `info` (always 0)
	*/
	( order: Layout, uplo: string, N: number, A: Complex128Array, LDA: number, IPIV: Int32Array, WORK: Complex128Array | null, strideWork: number ): number;

	/**
	* Computes the factorization of a complex symmetric matrix using Aasen's algorithm (blocked), using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param N - number of columns
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param IPIV - input array
	* @param strideIPIV - stride length for `IPIV`
	* @param offsetIPIV - starting index for `IPIV`
	* @param WORK - caller-owned workspace
	* @param strideWork - stride length for `WORK`
	* @param offsetWork - starting index for `WORK`
	* @returns `info` (always 0)
	*/
	strided( uplo: string, N: number, A: Complex128Array, strideA1: number, strideA2: number, offsetA: number, IPIV: Int32Array, strideIPIV: number, offsetIPIV: number, WORK: Complex128Array, strideWork: number, offsetWork: number ): number;
}

/**
* Computes the factorization of a complex symmetric matrix using Aasen's algorithm (blocked)
*/
declare var zsytrf_aa: Routine;


// EXPORTS //

export = zsytrf_aa;
