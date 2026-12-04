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
* Interface describing `zlarz`.
*/
interface Routine {
	/**
	* Applies a complex elementary reflector defined by RZ factorization
	*
	* @param order - storage layout
	* @param side - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param l - l
	* @param v - input array
	* @param strideV - stride length for `v`
	* @param tau - tau
	* @param C - input matrix
	* @param LDC - leading dimension of `C`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @returns result
	*/
	( order: Layout, side: string, M: number, N: number, l: number, v: Float64Array, strideV: number, tau: any, C: Float64Array, LDC: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Applies a complex elementary reflector defined by RZ factorization, using alternative indexing semantics.
	*
	* @param side - specifies the operation type
	* @param M - number of rows
	* @param N - number of columns
	* @param l - l
	* @param v - input array
	* @param strideV - stride length for `v`
	* @param offsetV - starting index for `V`
	* @param tau - tau
	* @param C - input matrix
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( side: string, M: number, N: number, l: number, v: Float64Array, strideV: number, offsetV: number, tau: any, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Applies a complex elementary reflector defined by RZ factorization
*/
declare var zlarz: Routine;


// EXPORTS //

export = zlarz;
