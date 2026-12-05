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

import { OperationSide, Layout } from '@stdlib/types/blas';
import { Complex128Array } from '@stdlib/types/array';

/**
* Interface describing `zlarf1f`.
*/
interface Routine {
	/**
	* Applies a complex elementary reflector `H = I - tau*v*v^H`, whose vector `v` has an implicit unit first element, to a complex M-by-N matrix C.
	*
	* @param order - storage layout
	* @param side - specifies the side of the operation
	* @param M - number of rows
	* @param N - number of columns
	* @param v - `v`
	* @param strideV - stride of `V`
	* @param tau - `tau`
	* @param C - `C`
	* @param LDC - leading dimension of `C`
	* @param WORK - workspace, or `null` to allocate it
	* @returns result
	*/
	( order: Layout, side: OperationSide, M: number, N: number, v: Complex128Array, strideV: number, tau: Complex128Array, C: Complex128Array, LDC: number, WORK: Complex128Array | null ): Complex128Array;

	/**
	* Applies a complex elementary reflector `H = I - tau*v*v^H`, whose vector `v` has an implicit unit first element, to a complex M-by-N matrix C, using alternative indexing semantics.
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
	strided( side: OperationSide, M: number, N: number, v: Complex128Array, strideV: number, offsetV: number, tau: Complex128Array, offsetTau: number, C: Complex128Array, strideC1: number, strideC2: number, offsetC: number, WORK: Complex128Array, strideWORK: number, offsetWORK: number ): Complex128Array;
}

/**
* Applies a complex elementary reflector `H = I - tau*v*v^H`, whose vector `v` has an implicit unit first element, to a complex M-by-N matrix C.
*/
declare var zlarf1f: Routine;


// EXPORTS //

export = zlarf1f;
