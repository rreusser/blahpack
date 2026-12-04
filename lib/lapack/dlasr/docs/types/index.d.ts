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
* Interface describing `dlasr`.
*/
interface Routine {
	/**
	* Applies a sequence of real plane rotations to a real general rectangular matrix.
	*
	* @param order - storage layout
	* @param side - specifies the side of the operation
	* @param pivot - `pivot`
	* @param direct - `direct`
	* @param M - number of rows
	* @param N - number of columns
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param A - `A`
	* @param LDA - leading dimension of `A`
	* @returns result
	*/
	( order: Layout, side: OperationSide, pivot: boolean, direct: string, M: number, N: number, c: Float64Array, strideC: number, s: Float64Array, strideS: number, A: Float64Array, LDA: number ): Float64Array;

	/**
	* Applies a sequence of real plane rotations to a real general rectangular matrix using alternative indexing semantics.
	*
	* @param side - specifies the side of the operation
	* @param pivot - `pivot`
	* @param direct - `direct`
	* @param M - number of rows
	* @param N - number of columns
	* @param c - `c`
	* @param strideC - stride of `C`
	* @param offsetC - starting index for `C`
	* @param s - `s`
	* @param strideS - stride of `S`
	* @param offsetS - starting index for `S`
	* @param A - `A`
	* @param strideA1 - stride of `A`
	* @param strideA2 - stride of `A`
	* @param offsetA - starting index for `A`
	* @returns result
	*/
	strided( side: OperationSide, pivot: boolean, direct: string, M: number, N: number, c: Float64Array, strideC: number, offsetC: number, s: Float64Array, strideS: number, offsetS: number, A: Float64Array, strideA1: number, strideA2: number, offsetA: number ): Float64Array;
}

/**
* Applies a sequence of real plane rotations to a real general rectangular matrix.
*/
declare var dlasr: Routine;


// EXPORTS //

export = dlasr;
