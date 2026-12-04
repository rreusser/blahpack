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

import { OperationSide } from '@stdlib/types/blas';

/**
* Interface describing `zgebak`.
*/
interface Routine {
	/**
	* Back-transforms eigenvectors after balancing by zgebal.
	*
	* @param job - `job`
	* @param side - specifies the side of the operation
	* @param N - number of columns
	* @param ilo - lower index
	* @param ihi - upper index
	* @param SCALE - `SCALE`
	* @param strideSCALE - stride of `SCALE`
	* @param M - number of rows
	* @param V - `V`
	* @param LDV - leading dimension of `V`
	* @returns result
	*/
	( job: string, side: OperationSide, N: number, ilo: number, ihi: number, SCALE: Float64Array, strideSCALE: number, M: number, V: Float64Array, LDV: number ): Float64Array;

	/**
	* Back-transforms eigenvectors after balancing by zgebal using alternative indexing semantics.
	*
	* @param job - `job`
	* @param side - specifies the side of the operation
	* @param N - number of columns
	* @param ilo - lower index
	* @param ihi - upper index
	* @param SCALE - `SCALE`
	* @param strideSCALE - stride of `SCALE`
	* @param offsetSCALE - starting index for `SCALE`
	* @param M - number of rows
	* @param V - `V`
	* @param strideV1 - stride of `V`
	* @param strideV2 - stride of `V`
	* @param offsetV - starting index for `V`
	* @returns result
	*/
	strided( job: string, side: OperationSide, N: number, ilo: number, ihi: number, SCALE: Float64Array, strideSCALE: number, offsetSCALE: number, M: number, V: Float64Array, strideV1: number, strideV2: number, offsetV: number ): Float64Array;
}

/**
* Back-transforms eigenvectors after balancing by zgebal.
*/
declare var zgebak: Routine;


// EXPORTS //

export = zgebak;
