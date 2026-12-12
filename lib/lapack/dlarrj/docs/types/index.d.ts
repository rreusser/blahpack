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
* Interface describing `dlarrj`.
*/
interface Routine {
	/**
	* Refine eigenvalue approximations using bisection given initial intervals.
	*
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param E2 - `E2`
	* @param strideE2 - stride of `E`
	* @param ifirst - index of the first eigenvalue to refine (0-based)
	* @param ilast - index of the last eigenvalue to refine (0-based)
	* @param rtol - `rtol`
	* @param offset - starting index for ``
	* @param w - `w`
	* @param strideW - stride of `W`
	* @param WERR - `WERR`
	* @param strideWERR - stride of `WERR`
	* @param WORK - `WORK`
	* @param IWORK - `IWORK`
	* @param pivmin - `pivmin`
	* @param spdiam - `spdiam`
	* @returns result
	*/
	( N: number, d: Float64Array, strideD: number, E2: number, strideE2: number, ifirst: number, ilast: number, rtol: number, offset: number, w: Float64Array, strideW: number, WERR: Float64Array, strideWERR: number, WORK: Float64Array, IWORK: Int32Array, pivmin: number, spdiam: number ): Float64Array;

	/**
	* Refine eigenvalue approximations using bisection given initial intervals using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param d - `d`
	* @param strideD - stride of `D`
	* @param offsetD - starting index for `D`
	* @param E2 - `E2`
	* @param strideE2 - stride of `E`
	* @param offsetE2 - starting index for `E2`
	* @param ifirst - index of the first eigenvalue to refine (0-based)
	* @param ilast - index of the last eigenvalue to refine (0-based)
	* @param rtol - `rtol`
	* @param offset - starting index for ``
	* @param w - `w`
	* @param strideW - stride of `W`
	* @param offsetW - starting index for `W`
	* @param WERR - `WERR`
	* @param strideWERR - stride of `WERR`
	* @param offsetWERR - starting index for `WERR`
	* @param WORK - `WORK`
	* @param strideWORK - stride of `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @param IWORK - `IWORK`
	* @param strideIWORK - stride of `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @param pivmin - `pivmin`
	* @param spdiam - `spdiam`
	* @returns result
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, E2: number, strideE2: number, offsetE2: number, ifirst: number, ilast: number, rtol: number, offset: number, w: Float64Array, strideW: number, offsetW: number, WERR: Float64Array, strideWERR: number, offsetWERR: number, WORK: Float64Array, strideWORK: number, offsetWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number, pivmin: number, spdiam: number ): Float64Array;
}

/**
* Refine eigenvalue approximations using bisection given initial intervals.
*/
declare var dlarrj: Routine;


// EXPORTS //

export = dlarrj;
