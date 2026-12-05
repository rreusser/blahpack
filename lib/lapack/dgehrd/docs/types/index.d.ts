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
* Interface describing `dgehrd`.
*/
interface Routine {
	/**
	* Reduces a real general matrix to upper Hessenberg form using blocked algorithm.
	*
	* @param order - storage layout
	* @param N - number of columns
	* @param ilo - lower index
	* @param ihi - upper index
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @param TAU - `TAU`
	* @param strideTAU - stride of `TAU`
	* @param WORK - `WORK`
	* @returns result
	*/
	( order: Layout, N: number, ilo: number, ihi: number, A: Float64Array, LDA: number, TAU: Float64Array, strideTAU: number, WORK: Float64Array ): Float64Array;

	/**
	* Reduces a real general matrix to upper Hessenberg form using blocked algorithm using alternative indexing semantics.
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
* Reduces a real general matrix to upper Hessenberg form using blocked algorithm.
*/
declare var dgehrd: Routine;


// EXPORTS //

export = dgehrd;
