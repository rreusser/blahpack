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

import { TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zgemqrt`.
*/
interface Routine {
	/**
	* Overwrites a complex M-by-N matrix C with op(Q)*C or C*op(Q), where Q is a unitary matrix defined as the product of K elementary reflectors stored in the compact WY representation produced by ZGEQRT
	*
	* @param order - storage layout
	* @param side - specifies the operation type
	* @param trans - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param nb - nb
	* @param V - input matrix
	* @param LDV - leading dimension of `V`
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param C - input matrix
	* @param LDC - leading dimension of `C`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @returns result
	*/
	( order: Layout, side: string, trans: TransposeOperation, M: number, N: number, K: number, nb: number, V: Float64Array, LDV: number, T: Float64Array, LDT: number, C: Float64Array, LDC: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Overwrites a complex M-by-N matrix C with op(Q)*C or C*op(Q), where Q is a unitary matrix defined as the product of K elementary reflectors stored in the compact WY representation produced by ZGEQRT, using alternative indexing semantics.
	*
	* @param side - specifies the operation type
	* @param trans - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param nb - nb
	* @param V - input matrix
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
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
	* @returns result
	*/
	strided( side: string, trans: TransposeOperation, M: number, N: number, K: number, nb: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Overwrites a complex M-by-N matrix C with op(Q)*C or C*op(Q), where Q is a unitary matrix defined as the product of K elementary reflectors stored in the compact WY representation produced by ZGEQRT
*/
declare var zgemqrt: Routine;


// EXPORTS //

export = zgemqrt;
