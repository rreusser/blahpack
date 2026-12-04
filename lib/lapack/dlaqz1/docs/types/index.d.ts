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

import { Layout } from '@stdlib/types/blas';

/**
* Interface describing `dlaqz1`.
*/
interface Routine {
	/**
	* Sets v to a scalar multiple of the first column of a product (real QZ shift)
	*
	* @param order - storage layout
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param B - input matrix
	* @param LDB - leading dimension of `B`
	* @param sr1 - sr1
	* @param sr2 - sr2
	* @param si - si
	* @param beta1 - beta1
	* @param beta2 - beta2
	* @param v - output array
	* @param strideV - stride length for `v`
	* @returns result
	*/
	( order: Layout, A: Float64Array, LDA: number, B: Float64Array, LDB: number, sr1: number, sr2: number, si: number, beta1: number, beta2: number, v: Float64Array, strideV: number ): Float64Array;

	/**
	* Sets v to a scalar multiple of the first column of a product (real QZ shift), using alternative indexing semantics.
	*
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param B - input matrix
	* @param strideB1 - stride of `B`
	* @param strideB2 - stride of `B`
	* @param offsetB - starting index for `B`
	* @param sr1 - sr1
	* @param sr2 - sr2
	* @param si - si
	* @param beta1 - beta1
	* @param beta2 - beta2
	* @param v - output array
	* @param strideV - stride length for `v`
	* @param offsetV - starting index for `V`
	* @returns result
	*/
	strided( A: Float64Array, strideA1: number, strideA2: number, offsetA: number, B: Float64Array, strideB1: number, strideB2: number, offsetB: number, sr1: number, sr2: number, si: number, beta1: number, beta2: number, v: Float64Array, strideV: number, offsetV: number ): Float64Array;
}

/**
* Sets v to a scalar multiple of the first column of a product (real QZ shift)
*/
declare var dlaqz1: Routine;


// EXPORTS //

export = dlaqz1;
