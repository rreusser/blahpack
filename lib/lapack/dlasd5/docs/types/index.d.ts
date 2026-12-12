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
* Interface describing `dlasd5`.
*/
interface Routine {
	/**
	* Compute the square root of the i-th eigenvalue of a positive symmetric rank-one modification of a 2-by-2 diagonal matrix.
	*
	* @param i - index of the eigenvalue to compute (0-based: 0 or 1)
	* @param D - `D`
	* @param strideD - stride of `D`
	* @param Z - `Z`
	* @param strideZ - stride of `Z`
	* @param DELTA - `DELTA`
	* @param strideDELTA - stride of `DELTA`
	* @param rho - `rho`
	* @param dsigma - `dsigma`
	* @param WORK - `WORK`
	* @returns result
	*/
	( i: number, D: Float64Array, strideD: number, Z: Float64Array, strideZ: number, DELTA: Float64Array, strideDELTA: number, rho: number, dsigma: number, WORK: Float64Array ): Float64Array;

	/**
	* Compute the square root of the i-th eigenvalue of a positive symmetric rank-one modification of a 2-by-2 diagonal matrix using alternative indexing semantics.
	*
	* @param i - index of the eigenvalue to compute (0-based: 0 or 1)
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param z - `z`
	* @param strideZ - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param DELTA - `DELTA`
	* @param strideDELTA - stride of `DELTA`
	* @param offsetDELTA - starting index for `DELTA`
	* @param rho - `rho`
	* @param dsigma - `dsigma`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @returns result
	*/
	strided( i: number, d: Float64Array, strideD: number, offsetD: number, z: Float64Array, strideZ: number, offsetZ: number, DELTA: Float64Array, strideDELTA: number, offsetDELTA: number, rho: number, dsigma: number, WORK: Float64Array, strideWORK: number, offsetWORK: number ): Float64Array;
}

/**
* Compute the square root of the i-th eigenvalue of a positive symmetric rank-one modification of a 2-by-2 diagonal matrix.
*/
declare var dlasd5: Routine;


// EXPORTS //

export = dlasd5;
