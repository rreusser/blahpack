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

import { Complex128Array } from '@stdlib/types/array';

/**
* Interface describing `zla_wwaddw`.
*/
interface Routine {
	/**
	* Adds a complex vector `W` into a doubled-single accumulation vector `(X, Y)`.
	*
	* @param N - number of elements
	* @param x - high-order part of the doubled-single accumulation vector
	* @param strideX - stride length for `x`
	* @param y - low-order part of the doubled-single accumulation vector
	* @param strideY - stride length for `y`
	* @param w - vector to be added
	* @param strideW - stride length for `w`
	* @returns `x`
	*/
	( N: number, x: Complex128Array, strideX: number, y: Complex128Array, strideY: number, w: Complex128Array, strideW: number ): Complex128Array;

	/**
	* Adds a complex vector `W` into a doubled-single accumulation vector `(X, Y)` using alternative indexing semantics.
	*
	* @param N - number of elements
	* @param x - high-order part of the doubled-single accumulation vector
	* @param strideX - stride length for `x`
	* @param offsetX - starting index for `x`
	* @param y - low-order part of the doubled-single accumulation vector
	* @param strideY - stride length for `y`
	* @param offsetY - starting index for `y`
	* @param w - vector to be added
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `w`
	* @returns `x`
	*/
	strided( N: number, x: Complex128Array, strideX: number, offsetX: number, y: Complex128Array, strideY: number, offsetY: number, w: Complex128Array, strideW: number, offsetW: number ): Complex128Array;
}

/**
* Adds a complex vector `W` into a doubled-single accumulation vector `(X, Y)`.
*/
declare var zla_wwaddw: Routine;


// EXPORTS //

export = zla_wwaddw;
