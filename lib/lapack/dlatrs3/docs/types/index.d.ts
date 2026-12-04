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
* Interface describing `dlatrs3`.
*/
interface Routine {
	/**
	* solves a triangular system of equations with the scale factors set to prevent overflow.
	*
	* @param order - storage layout
	* @param uplo - specifies the operation type
	* @param trans - specifies the operation type
	* @param diag - specifies the operation type
	* @param normin - specifies the operation type
	* @param N - number of columns
	* @param nrhs - nrhs
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param X - input matrix
	* @param LDX - leading dimension of `X`
	* @param SCALE - input array
	* @param strideSCALE - stride length for `SCALE`
	* @param CNORM - input array
	* @param strideCNORM - stride length for `CNORM`
	* @param WORK - output array
	* @returns result
	*/
	( order: Layout, uplo: string, trans: TransposeOperation, diag: string, normin: string, N: number, nrhs: number, A: Float64Array, LDA: number, X: Float64Array, LDX: number, SCALE: Float64Array, strideSCALE: number, CNORM: Float64Array, strideCNORM: number, WORK: Float64Array ): Float64Array;

	/**
	* solves a triangular system of equations with the scale factors set to prevent overflow., using alternative indexing semantics.
	*
	* @param uplo - specifies the operation type
	* @param trans - specifies the operation type
	* @param diag - specifies the operation type
	* @param normin - specifies the operation type
	* @param N - number of columns
	* @param nrhs - nrhs
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param X - input matrix
	* @param strideX1 - stride of `X`
	* @param strideX2 - stride of `X`
	* @param offsetX - starting index for `X`
	* @param SCALE - input array
	* @param strideSCALE - stride length for `SCALE`
	* @param offsetSCALE - starting index for `SCALE`
	* @param CNORM - input array
	* @param strideCNORM - stride length for `CNORM`
	* @param offsetCNORM - starting index for `CNORM`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( uplo: string, trans: TransposeOperation, diag: string, normin: string, N: number, nrhs: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, X: Float64Array, strideX1: number, strideX2: number, offsetX: number, SCALE: Float64Array, strideSCALE: number, offsetSCALE: number, CNORM: Float64Array, strideCNORM: number, offsetCNORM: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* solves a triangular system of equations with the scale factors set to prevent overflow.
*/
declare var dlatrs3: Routine;


// EXPORTS //

export = dlatrs3;
