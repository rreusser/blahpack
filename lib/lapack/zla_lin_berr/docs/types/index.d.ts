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



/**
* Interface describing `zla_lin_berr`.
*/
interface Routine {
	/**
	* Computes a component-wise relative backward error
	*
	* @param N - number of columns
	* @param nz - nz
	* @param nrhs - nrhs
	* @param res - input array
	* @param LDRES - leading dimension of `res` (layout API) or strideRES1 (strided)
	* @param ayb - input array
	* @param strideAYB - stride length for `ayb`
	* @param berr - input array
	* @param strideBERR - stride length for `berr`
	* @returns result
	*/
	( N: number, nz: number, nrhs: number, res: Float64Array, LDRES: number, ayb: Float64Array, LDAYB: number, berr: Float64Array ): Float64Array;

	/**
	* Computes a component-wise relative backward error, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param nz - nz
	* @param nrhs - nrhs
	* @param res - input array
	* @param LDRES - leading dimension of `res` (layout API) or strideRES1 (strided)
	* @param offsetRES - starting index for `RES`
	* @param ayb - input array
	* @param strideAYB - stride length for `ayb`
	* @param offsetAYB - starting index for `AYB`
	* @param berr - input array
	* @param strideBERR - stride length for `berr`
	* @param offsetBERR - starting index for `BERR`
	* @returns result
	*/
	strided( N: number, nz: number, nrhs: number, res: Float64Array, strideRES1: number, strideRES2: number, offsetRES: number, ayb: Float64Array, strideAYB1: number, strideAYB2: number, offsetAYB: number, berr: Float64Array, strideBERR: number, offsetBERR: number ): Float64Array;
}

/**
* Computes a component-wise relative backward error
*/
declare var zla_lin_berr: Routine;


// EXPORTS //

export = zla_lin_berr;
