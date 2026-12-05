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
* Interface describing `zla_gbrpvgrw`.
*/
interface Routine {
	/**
	* Computes the reciprocal pivot growth factor `norm(A)/norm(U)` for a complex general banded matrix.
	*
	* @param order - storage layout
	* @param N - number of columns
	* @param kl - number of subdiagonals
	* @param ku - number of superdiagonals
	* @param ncols - `ncols`
	* @param AB - `AB`
	* @param LDAB - leading dimension of `AB`
	* @param AFB - `AFB`
	* @param LDAFB - leading dimension of `AFB`
	* @returns result
	*/
	( order: Layout, N: number, kl: number, ku: number, ncols: number, AB: Float64Array, LDAB: number, AFB: Float64Array, LDAFB: number ): Float64Array;

	/**
	* Computes the reciprocal pivot growth factor `norm(A)/norm(U)` for a complex general banded matrix using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param kl - number of subdiagonals
	* @param ku - number of superdiagonals
	* @param ncols - `ncols`
	* @param AB - `AB`
	* @param strideAB1 - stride of `AB`
	* @param strideAB2 - stride of `AB`
	* @param offsetAB - starting index for `AB`
	* @param AFB - `AFB`
	* @param strideAFB1 - stride of `AFB`
	* @param strideAFB2 - stride of `AFB`
	* @param offsetAFB - starting index for `AFB`
	* @returns result
	*/
	strided( N: number, kl: number, ku: number, ncols: number, AB: Float64Array, strideAB1: number, strideAB2: number, offsetAB: number, AFB: Float64Array, strideAFB1: number, strideAFB2: number, offsetAFB: number ): Float64Array;
}

/**
* Computes the reciprocal pivot growth factor `norm(A)/norm(U)` for a complex general banded matrix.
*/
declare var zla_gbrpvgrw: Routine;


// EXPORTS //

export = zla_gbrpvgrw;
