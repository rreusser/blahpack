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
* Interface describing `zlarzt`.
*/
interface Routine {
	/**
	* Forms the triangular factor T of a complex block reflector
	*
	* @param order - storage layout
	* @param direct - specifies the operation type
	* @param storev - specifies the operation type
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param V - input matrix
	* @param LDV - leading dimension of `V`
	* @param TAU - input array
	* @param strideTAU - stride length for `TAU`
	* @param T - output matrix
	* @param LDT - leading dimension of `T`
	* @returns result
	*/
	( order: Layout, direct: string, storev: string, N: number, K: number, V: Float64Array, LDV: number, TAU: Float64Array, strideTAU: number, T: Float64Array, LDT: number ): Float64Array;

	/**
	* Forms the triangular factor T of a complex block reflector, using alternative indexing semantics.
	*
	* @param direct - specifies the operation type
	* @param storev - specifies the operation type
	* @param N - number of columns
	* @param K - number of superdiagonals
	* @param V - input matrix
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
	* @param TAU - input array
	* @param strideTAU - stride length for `TAU`
	* @param offsetTAU - starting index for `TAU`
	* @param T - output matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @returns result
	*/
	strided( direct: string, storev: string, N: number, K: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number, TAU: Float64Array, strideTAU: number, offsetTAU: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number ): Float64Array;
}

/**
* Forms the triangular factor T of a complex block reflector
*/
declare var zlarzt: Routine;


// EXPORTS //

export = zlarzt;
