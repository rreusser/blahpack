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

/**
* Interface describing `zlarfb_gett`.
*/
interface Routine {
	/**
	* Applies a complex Householder block reflector to a triangular-pentagonal matrix
	*
	* @param order - storage layout
	* @param ident - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param B - input matrix
	* @param LDB - leading dimension of `B`
	* @param WORK - output matrix
	* @param LDWORK - leading dimension of `WORK`
	* @returns result
	*/
	( order: Layout, ident: string, M: number, N: number, K: number, T: Float64Array, LDT: number, A: Float64Array, LDA: number, B: Float64Array, LDB: number, WORK: Float64Array, LDWORK: number ): Float64Array;

	/**
	* Applies a complex Householder block reflector to a triangular-pentagonal matrix, using alternative indexing semantics.
	*
	* @param ident - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param T - input matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - input matrix
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param WORK - output matrix
	* @param strideWORK1 - stride of `WORK`
	* @param strideWORK2 - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( ident: string, M: number, N: number, K: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, WORK: Float64Array, strideWORK1: number, strideWORK2: number, offsetWORK: number ): Float64Array;
}

/**
* Applies a complex Householder block reflector to a triangular-pentagonal matrix
*/
declare var zlarfb_gett: Routine;


// EXPORTS //

export = zlarfb_gett;
