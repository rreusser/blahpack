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
* Interface describing `dlaqtr`.
*/
interface Routine {
	/**
	* Solves a real quasi-triangular system of equations
	*
	* @param order - storage layout
	* @param ltran - ltran
	* @param lreal - lreal
	* @param N - number of columns
	* @param T - input matrix
	* @param LDT - leading dimension of `T`
	* @param b - input array
	* @param strideB - stride length for `b`
	* @param w - w
	* @param scale - scale
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param WORK - output array
	* @returns result
	*/
	( order: Layout, ltran: boolean, lreal: boolean, N: number, T: Float64Array, LDT: number, b: Float64Array, strideB: number, w: number, scale: number, x: Float64Array, strideX: number, WORK: Float64Array ): Float64Array;

	/**
	* Solves a real quasi-triangular system of equations, using alternative indexing semantics.
	*
	* @param ltran - ltran
	* @param lreal - lreal
	* @param N - number of columns
	* @param T - input matrix
	* @param strideT1 - stride of `T`
	* @param strideT2 - stride of `T`
	* @param offsetT - starting index for `T`
	* @param b - input array
	* @param strideB - stride length for `b`
	* @param offsetB - starting index for `B`
	* @param w - w
	* @param scale - scale
	* @param x - input array
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `X`
	* @param WORK - output array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( ltran: boolean, lreal: boolean, N: number, T: Float64Array, strideT1: number, strideT2: number, offsetT: number, b: Float64Array, strideB: number, offsetB: number, w: number, scale: number, x: Float64Array, strideX: number, offsetX: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Solves a real quasi-triangular system of equations
*/
declare var dlaqtr: Routine;


// EXPORTS //

export = dlaqtr;
