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
* Interface describing `zgsvj1`.
*/
interface Routine {
	/**
	* Pre-processor for zgesvj applying Jacobi rotations to off-diagonal block pivots
	*
	* @param order - storage layout
	* @param jobv - jobv
	* @param M - number of rows
	* @param N - number of columns
	* @param n1 - n1
	* @param A - input matrix
	* @param LDA - leading dimension of `A`
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param sva - input array
	* @param strideSVA - stride length for `sva`
	* @param mv - mv
	* @param V - output matrix
	* @param LDV - leading dimension of `V`
	* @param eps - eps
	* @param sfmin - sfmin
	* @param tol - tol
	* @param nsweep - nsweep
	* @param work - input array
	* @param strideWORK - stride length for `work`
	* @returns result
	*/
	( order: Layout, jobv: number, M: number, N: number, n1: number, A: Float64Array, LDA: number, d: Float64Array, strideD: number, sva: Float64Array, strideSVA: number, mv: number, V: Float64Array, LDV: number, eps: number, sfmin: number, tol: number, nsweep: number, work: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Pre-processor for zgesvj applying Jacobi rotations to off-diagonal block pivots, using alternative indexing semantics.
	*
	* @param jobv - jobv
	* @param M - number of rows
	* @param N - number of columns
	* @param n1 - n1
	* @param A - input matrix
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param sva - input array
	* @param strideSVA - stride length for `sva`
	* @param offsetSVA - starting index for `SVA`
	* @param mv - mv
	* @param V - output matrix
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
	* @param eps - eps
	* @param sfmin - sfmin
	* @param tol - tol
	* @param nsweep - nsweep
	* @param work - input array
	* @param strideWORK - stride length for `work`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( jobv: number, M: number, N: number, n1: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, d: Float64Array, strideD: number, offsetD: number, sva: Float64Array, strideSVA: number, offsetSVA: number, mv: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number, eps: number, sfmin: number, tol: number, nsweep: number, work: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Pre-processor for zgesvj applying Jacobi rotations to off-diagonal block pivots
*/
declare var zgsvj1: Routine;


// EXPORTS //

export = zgsvj1;
