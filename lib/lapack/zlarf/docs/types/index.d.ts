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
* Interface describing `zlarf`.
*/
interface Routine {
	/**
	* Apply a complex elementary reflector H to a complex M-by-N matrix C.
	*
	* @param order - storage layout
	* @param side - specifies the side of the operation
	* @param M - number of rows
	* @param N - number of columns
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param tau - `tau`
	* @param offsetTau - starting index for `Tau`
	* @param C - `C`
	* @param LDC - leading dimension of `C`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @returns result
	*/
	( order: Layout, side: OperationSide, M: number, N: number, v: Float64Array, strideV: number, tau: number, offsetTau: number, C: Float64Array, LDC: number, WORK: Float64Array, strideWORK: number ): Float64Array;

	/**
	* Apply a complex elementary reflector H to a complex M-by-N matrix C, using alternative indexing semantics.
	*
	* @param side - specifies the side of the operation
	* @param M - number of rows
	* @param N - number of columns
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param offsetV - starting index for `V`
	* @param tau - `tau`
	* @param offsetTau - starting index for `Tau`
	* @param C - `C`
	* @param strideC1 - stride of `C`
	* @param strideC2 - stride of `C`
	* @param offsetC - starting index for `C`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( side: OperationSide, M: number, N: number, v: Float64Array, strideV: number, offsetV: number, tau: number, offsetTau: number, C: Float64Array, strideC1: number, strideC2: number, offsetC: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Apply a complex elementary reflector H to a complex M-by-N matrix C.
*/
declare var zlarf: Routine;


// EXPORTS //

export = zlarf;
