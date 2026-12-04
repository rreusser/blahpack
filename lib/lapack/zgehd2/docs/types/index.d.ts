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
* Interface describing `zgehd2`.
*/
interface Routine {
	/**
	* Reduces a complex general matrix to upper Hessenberg form using unblocked algorithm.
	*
	* @param order - storage layout (`'row-major'` or `'column-major'`)
	* @param N - order of the matrix `A`
	* @param ilo - lower index of the balanced matrix (1-based)
	* @param ihi - upper index of the balanced matrix (1-based)
	* @param A - input/output matrix; on exit, the upper Hessenberg matrix and the reflectors
	* @param LDA - leading dimension of `A`
	* @param TAU - output array of scalar factors of the elementary reflectors (length `N-1`)
	* @param strideTAU - stride length for `TAU`
	* @param WORK - workspace (or `null` to allocate one internally)
	* @returns status code
	*/
	( order: Layout, N: number, ilo: number, ihi: number, A: Complex128Array, LDA: number, TAU: Complex128Array, strideTAU: number, WORK: Complex128Array | null ): number;

	/**
	* Reduces a complex general matrix to upper Hessenberg form using unblocked algorithm using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param ilo - lower index
	* @param ihi - upper index
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param TAU - `TAU`
	* @param strideTAU - stride of `TAU`
	* @param offsetTAU - starting index for `TAU`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( N: number, ilo: number, ihi: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, TAU: Float64Array, strideTAU: number, offsetTAU: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Reduces a complex general matrix to upper Hessenberg form using unblocked algorithm.
*/
declare var zgehd2: Routine;


// EXPORTS //

export = zgehd2;
