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
* Interface describing `zlatsqr`.
*/
interface Routine {
	/**
	* Computes a blocked Tall-Skinny QR (TSQR) factorization of a complex `M`-by-`N` matrix (with `M >= N`).
	*
	* @param order - storage layout
	* @param M - number of rows of `A`
	* @param N - number of columns of `A`
	* @param mb - row block size
	* @param nb - column block size
	* @param A - input/output matrix
	* @param LDA - leading dimension of `A`
	* @param T - output matrix of upper triangular block reflector factors
	* @param LDT - leading dimension of `T`
	* @param WORK - workspace array
	* @returns status code (`0` = success)
	*/
	( order: Layout, M: number, N: number, mb: number, nb: number, A: Complex128Array, LDA: number, T: Complex128Array, LDT: number, WORK: Complex128Array ): number;

	/**
	* Computes a blocked Tall-Skinny QR (TSQR) factorization of a complex `M`-by-`N` matrix (with `M >= N`), using alternative indexing semantics.
	*
	* @param M - number of rows of `A`
	* @param N - number of columns of `A`
	* @param mb - row block size
	* @param nb - column block size
	* @param A - input/output matrix
	* @param strideA1 - stride of dimension 1 of `A`
	* @param strideA2 - stride of dimension 2 of `A`
	* @param offsetA - starting index for `A`
	* @param T - output matrix of upper triangular block reflector factors
	* @param strideT1 - stride of dimension 1 of `T`
	* @param strideT2 - stride of dimension 2 of `T`
	* @param offsetT - starting index for `T`
	* @param WORK - workspace array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns status code (`0` = success)
	*/
	strided( M: number, N: number, mb: number, nb: number, A: Complex128Array, strideA1: number, strideA2: number, offsetA: number, T: Complex128Array, strideT1: number, strideT2: number, offsetT: number, WORK: Complex128Array, strideWORK: number, offsetWORK: number ): number;
}

/**
* Computes a blocked Tall-Skinny QR (TSQR) factorization of a complex `M`-by-`N` matrix (with `M >= N`).
*/
declare var zlatsqr: Routine;


// EXPORTS //

export = zlatsqr;
