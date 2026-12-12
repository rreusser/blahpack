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
* Interface describing `dlaed5`.
*/
interface Routine {
	/**
	* Solves the 2-by-2 secular equation.
	*
	* @param i - index of the eigenvalue to compute (0-based: 0 or 1)
	* @param D - `D`
	* @param Z - `Z`
	* @param DELTA - `DELTA`
	* @param rho - `rho`
	* @param dlam - `dlam`
	* @returns result
	*/
	( i: number, D: Float64Array, Z: Float64Array, DELTA: Float64Array, rho: number, dlam: number ): Float64Array;

	/**
	* Solves the 2-by-2 secular equation using alternative indexing semantics.
	*
	* @param i - index of the eigenvalue to compute (0-based: 0 or 1)
	* @param D - `D`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param Z - `Z`
	* @param strideZ - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param DELTA - `DELTA`
	* @param strideDELTA - stride of `DELTA`
	* @param offsetDELTA - starting index for `DELTA`
	* @param rho - `rho`
	* @param dlam - `dlam`
	* @returns result
	*/
	strided( i: number, D: Float64Array, strideD: number, offsetD: number, Z: Float64Array, strideZ: number, offsetZ: number, DELTA: Float64Array, strideDELTA: number, offsetDELTA: number, rho: number, dlam: number ): Float64Array;
}

/**
* Solves the 2-by-2 secular equation.
*/
declare var dlaed5: Routine;


// EXPORTS //

export = dlaed5;
