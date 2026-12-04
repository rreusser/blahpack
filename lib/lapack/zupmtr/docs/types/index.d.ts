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

import { OperationSide, MatrixTriangle, TransposeOperation } from '@stdlib/types/blas';

/**
* Interface describing `zupmtr`.
*/
interface Routine {
	/**
	* Overwrites a general complex matrix with a transformation from the unitary matrix Q returned by zhptrd.
	*
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param M - number of rows
	* @param N - number of columns
	* @param AP - `AP`
	* @param TAU - `TAU`
	* @param C - `C`
	* @param LDC - leading dimension of `C`
	* @param WORK - `WORK`
	* @returns result
	*/
	( side: OperationSide, uplo: MatrixTriangle, trans: TransposeOperation, M: number, N: number, AP: Float64Array, TAU: Float64Array, C: Float64Array, LDC: number, WORK: Float64Array ): Float64Array;

	/**
	* Overwrites a general complex matrix with a transformation from the unitary matrix Q returned by zhptrd using alternative indexing semantics.
	*
	* @param side - specifies the side of the operation
	* @param uplo - specifies whether the upper or lower triangular part is referenced
	* @param trans - specifies whether the matrix should be transposed
	* @param M - number of rows
	* @param N - number of columns
	* @param AP - `AP`
	* @param strideAP - stride of `AP`
	* @param offsetAP - starting index for `AP`
	* @param TAU - `TAU`
	* @param strideTAU - stride of `TAU`
	* @param offsetTAU - starting index for `TAU`
	* @param C - `C`
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( side: OperationSide, uplo: MatrixTriangle, trans: TransposeOperation, M: number, N: number, AP: Float64Array, strideAP: number, offsetAP: number, TAU: Float64Array, strideTAU: number, offsetTAU: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Overwrites a general complex matrix with a transformation from the unitary matrix Q returned by zhptrd.
*/
declare var zupmtr: Routine;


// EXPORTS //

export = zupmtr;
