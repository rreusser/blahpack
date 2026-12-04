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

import { OperationSide, Layout } from '@stdlib/types/blas';

/**
* Interface describing `zggbak`.
*/
interface Routine {
	/**
	* Back-transform eigenvectors of a balanced pair of general real matrices.
	*
	* @param order - storage layout
	* @param job - `job`
	* @param side - specifies the side of the operation
	* @param N - number of columns
	* @param ilo - lower index
	* @param ihi - upper index
	* @param LSCALE - `LSCALE`
	* @param strideLSCALE - stride of `LSCALE`
	* @param RSCALE - `RSCALE`
	* @param strideRSCALE - stride of `RSCALE`
	* @param M - number of rows
	* @param V - `V`
	* @param LDV - leading dimension of `V`
	* @returns result
	*/
	( order: Layout, job: string, side: OperationSide, N: number, ilo: number, ihi: number, LSCALE: Float64Array, strideLSCALE: number, RSCALE: Float64Array, strideRSCALE: number, M: number, V: Float64Array, LDV: number ): Float64Array;

	/**
	* Back-transform eigenvectors of a balanced pair of general real matrices using alternative indexing semantics.
	*
	* @param job - `job`
	* @param side - specifies the side of the operation
	* @param N - number of columns
	* @param ilo - lower index
	* @param ihi - upper index
	* @param LSCALE - `LSCALE`
	* @param strideLSCALE - stride of `LSCALE`
	* @param offsetLSCALE - starting index for `LSCALE`
	* @param RSCALE - `RSCALE`
	* @param strideRSCALE - stride of `RSCALE`
	* @param offsetRSCALE - starting index for `RSCALE`
	* @param M - number of rows
	* @param V - `V`
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
	* @returns result
	*/
	strided( job: string, side: OperationSide, N: number, ilo: number, ihi: number, LSCALE: Float64Array, strideLSCALE: number, offsetLSCALE: number, RSCALE: Float64Array, strideRSCALE: number, offsetRSCALE: number, M: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number ): Float64Array;
}

/**
* Back-transform eigenvectors of a balanced pair of general real matrices.
*/
declare var zggbak: Routine;


// EXPORTS //

export = zggbak;
