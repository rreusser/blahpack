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
* Interface describing `dlahr2`.
*/
interface Routine {
	/**
	* Reduces NB columns of a real general n-by-(n-k+1) matrix A.
	*
	* @param order - storage layout (`'row-major'` or `'column-major'`)
	* @param N - number of rows of `A`
	* @param K - offset for the reduction
	* @param nb - number of columns to reduce
	* @param A - input/output `N`-by-`(N-K+1)` matrix
	* @param LDA - leading dimension of `A`
	* @param tau - output array of scalar factors (length `nb`)
	* @param strideTAU - stride length for `tau`
	* @param T - output `nb`-by-`nb` upper triangular matrix
	* @param LDT - leading dimension of `T`
	* @param Y - output `N`-by-`nb` matrix
	* @param LDY - leading dimension of `Y`
	*/
	( order: Layout, N: number, K: number, nb: number, A: Float64Array, LDA: number, tau: Float64Array, strideTAU: number, T: Float64Array, LDT: number, Y: Float64Array, LDY: number ): void;

	/**
	* Reduces NB columns of a real general n-by-(n-k+1) matrix A using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param K - inner dimension
	* @param nb - `nb`
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @param tau - `tau`
	* @param strideTAU - stride of `TAU`
	* @param offsetTAU - starting index for `TAU`
	* @param T - `T`
	* @param strideT1 - stride of dimension 1 of `T`
	* @param strideT2 - stride of dimension 2 of `T`
	* @param offsetT - starting index for `T`
	* @param Y - `Y`
	* @param strideY1 - stride of dimension 1 of `Y`
	* @param strideY2 - stride of dimension 2 of `Y`
	* @param offsetY - starting index for `Y`
	* @returns result
	*/
	strided( N: number, K: number, nb: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number, tau: Float64Array, strideTAU: number, offsetTAU: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, Y: Float64Array, strideY1: number, strideY2: number, offsetY: number ): Float64Array;
}

/**
* Reduces NB columns of a real general n-by-(n-k+1) matrix A.
*/
declare var dlahr2: Routine;


// EXPORTS //

export = dlahr2;
