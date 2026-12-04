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

/**
* Interface describing `dlaed6`.
*/
interface Routine {
	/**
	* Computes the positive or negative root (closest to the origin) of the secular equation.
	*
	* @param kniter - `kniter`
	* @param orgati - `orgati`
	* @param rho - `rho`
	* @param d - `d`
	* @param z - `z`
	* @param finit - `finit`
	* @param tau - `tau`
	* @returns result
	*/
	( kniter: number, orgati: number, rho: number, d: Float64Array, z: Float64Array, finit: number, tau: number ): Float64Array;

	/**
	* Computes the positive or negative root (closest to the origin) of the secular equation using alternative indexing semantics.
	*
	* @param kniter - `kniter`
	* @param orgati - `orgati`
	* @param rho - `rho`
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param z - `z`
	* @param strideZ - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param finit - `finit`
	* @param tau - `tau`
	* @returns result
	*/
	strided( kniter: number, orgati: number, rho: number, d: Float64Array, strideD: number, offsetD: number, z: Float64Array, strideZ: number, offsetZ: number, finit: number, tau: number ): Float64Array;
}

/**
* Computes the positive or negative root (closest to the origin) of the secular equation.
*/
declare var dlaed6: Routine;


// EXPORTS //

export = dlaed6;
