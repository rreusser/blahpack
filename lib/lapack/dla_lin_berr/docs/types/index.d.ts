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
* Interface describing `dla_lin_berr`.
*/
interface Routine {
	/**
	* Computes a component-wise relative backward error
	*
	* @param N - number of columns
	* @param nz - nz
	* @param nrhs - nrhs
	* @param res - input array
	* @param strideRES - stride length for `res`
	* @param ayb - input array
	* @param strideAYB - stride length for `ayb`
	* @param berr - input array
	* @param strideBERR - stride length for `berr`
	* @returns result
	*/
	( N: number, nz: number, nrhs: number, res: Float64Array, strideRES: number, ayb: Float64Array, strideAYB: number, berr: Float64Array, strideBERR: number ): Float64Array;

	/**
	* Computes a component-wise relative backward error, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param nz - nz
	* @param nrhs - nrhs
	* @param res - input array
	* @param strideRES - stride length for `res`
	* @param offsetRES - starting index for `RES`
	* @param ayb - input array
	* @param strideAYB - stride length for `ayb`
	* @param offsetAYB - starting index for `AYB`
	* @param berr - input array
	* @param strideBERR - stride length for `berr`
	* @param offsetBERR - starting index for `BERR`
	* @returns result
	*/
	strided( N: number, nz: number, nrhs: number, res: Float64Array, strideRES: number, offsetRES: number, ayb: Float64Array, strideAYB: number, offsetAYB: number, berr: Float64Array, strideBERR: number, offsetBERR: number ): Float64Array;
}

/**
* Computes a component-wise relative backward error
*/
declare var dla_lin_berr: Routine;


// EXPORTS //

export = dla_lin_berr;
