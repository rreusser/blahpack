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

import { TransposeOperation } from '@stdlib/types/blas';

/**
* Interface describing `zlagtm`.
*/
interface Routine {
	/**
	* Perform a matrix-vector product of the form C := alpha*A*B + beta*C where A is a complex tridiagonal matrix.
	*
	* @param trans - specifies whether the matrix should be transposed
	* @param N - number of columns
	* @param nrhs - number of right-hand sides
	* @param alpha - scalar constant
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @param X - `X`
	* @param LDX - leading dimension of `X`
	* @param beta - scalar constant
	* @param B - `B`
	* @param LDB - leading dimension of `B`
	* @returns result
	*/
	( trans: TransposeOperation, N: number, nrhs: number, alpha: number, DL: Float64Array, strideDL: number, d: Float64Array, strideD: number, DU: Float64Array, strideDU: number, X: Float64Array, LDX: number, beta: number, B: Float64Array, LDB: number ): Float64Array;

	/**
	* Perform a matrix-vector product of the form C := alpha*A*B + beta*C where A is a complex tridiagonal matrix using alternative indexing semantics.
	*
	* @param trans - specifies whether the matrix should be transposed
	* @param N - number of columns
	* @param nrhs - number of right-hand sides
	* @param alpha - scalar constant
	* @param DL - `DL`
	* @param strideDL - stride of `DL`
	* @param offsetDL - starting index for `DL`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param DU - `DU`
	* @param strideDU - stride of `DU`
	* @param offsetDU - starting index for `DU`
	* @param X - `X`
	* @param strideX1 - stride of `X`
	* @param strideX2 - stride of `X`
	* @param offsetX - starting index for `X`
	* @param beta - scalar constant
	* @param B - `B`
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @returns result
	*/
	strided( trans: TransposeOperation, N: number, nrhs: number, alpha: number, DL: Float64Array, strideDL: number, offsetDL: number, d: Float64Array, strideD: number, offsetD: number, DU: Float64Array, strideDU: number, offsetDU: number, X: Float64Array, strideX1: number, strideX2: number, offsetX: number, beta: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number ): Float64Array;
}

/**
* Perform a matrix-vector product of the form C := alpha*A*B + beta*C where A is a complex tridiagonal matrix.
*/
declare var zlagtm: Routine;


// EXPORTS //

export = zlagtm;
