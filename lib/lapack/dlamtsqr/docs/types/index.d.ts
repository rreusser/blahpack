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

import { TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `dlamtsqr`.
*/
interface Routine {
	/**
	* applies an orthogonal matrix from a TSQR factorization to a real M-by-N matrix
	*
	* @param order - storage layout
	* @param side - specifies the operation type
	* @param trans - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param mb - mb
	* @param nb - nb
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param C - input matrix
	* @param LDC - leading dimension of `C`
	* @param WORK - output array
	* @param lwork - lwork
	* @returns result
	*/
	( order: Layout, side: string, trans: TransposeOperation, M: number, N: number, K: number, mb: number, nb: number, A: Float64Array, LDA: number, T: Float64Array, LDT: number, C: Float64Array, LDC: number, WORK: Float64Array, lwork: number ): Float64Array;

	/**
	* applies an orthogonal matrix from a TSQR factorization to a real M-by-N matrix, using alternative indexing semantics.
	*
	* @param side - specifies the operation type
	* @param trans - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param mb - mb
	* @param nb - nb
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param T - input matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param C - input matrix
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @param lwork - lwork
	* @returns result
	*/
	strided( side: string, trans: TransposeOperation, M: number, N: number, K: number, mb: number, nb: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, WORK: Float64Array, strideWORK: number, offsetWORK: number, lwork: number ): Float64Array;
}

/**
* applies an orthogonal matrix from a TSQR factorization to a real M-by-N matrix
*/
declare var dlamtsqr: Routine;


// EXPORTS //

export = dlamtsqr;
