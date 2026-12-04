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

import { OperationSide, TransposeOperation, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zlarfb`.
*/
interface Routine {
	/**
	* Apply a complex block reflector H or its conjugate-transpose H^H to a.
	*
	* @param order - storage layout
	* @param side - specifies the side of the operation
	* @param trans - specifies whether the matrix should be transposed
	* @param direct - `direct`
	* @param storev - `storev`
	* @param M - number of rows
	* @param N - number of columns
	* @param K - inner dimension
	* @param V - `V`
	* @param LDV - leading dimension of `V`
	* @param T - `T`
	* @param LDT - leading dimension of `T`
	* @param C - `C`
	* @param LDC - leading dimension of `C`
	* @param WORK - `WORK`
	* @param LDWORK - leading dimension of `WORK`
	* @returns result
	*/
	( order: Layout, side: OperationSide, trans: TransposeOperation, direct: string, storev: string, M: number, N: number, K: number, V: Float64Array, LDV: number, T: Float64Array, LDT: number, C: Float64Array, LDC: number, WORK: Float64Array, LDWORK: number ): Float64Array;

	/**
	* Apply a complex block reflector H or its conjugate-transpose H^H to a using alternative indexing semantics.
	*
	* @param side - specifies the side of the operation
	* @param trans - specifies whether the matrix should be transposed
	* @param direct - `direct`
	* @param storev - `storev`
	* @param M - number of rows
	* @param N - number of columns
	* @param K - inner dimension
	* @param V - `V`
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
	* @param T - `T`
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param C - `C`
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @param WORK - `WORK`
	* @param strideWORK1 - stride of `WORK`
	* @param strideWORK2 - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( side: OperationSide, trans: TransposeOperation, direct: string, storev: string, M: number, N: number, K: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, WORK: Float64Array, strideWORK1: number, strideWORK2: number, offsetWORK: number ): Float64Array;
}

/**
* Apply a complex block reflector H or its conjugate-transpose H^H to a.
*/
declare var zlarfb: Routine;


// EXPORTS //

export = zlarfb;
