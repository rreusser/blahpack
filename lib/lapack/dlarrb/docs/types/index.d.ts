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



/**
* Interface describing `dlarrb`.
*/
interface Routine {
	/**
	* Provides limited bisection to locate eigenvalues for more accuracy
	*
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param LLD - input array
	* @param strideLLD - stride length for `LLD`
	* @param ifirst - index of the first eigenvalue to refine (0-based)
	* @param ilast - index of the last eigenvalue to refine (0-based)
	* @param rtol1 - rtol1
	* @param rtol2 - rtol2
	* @param offset - offset
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param WGAP - input array
	* @param strideWGAP - stride length for `WGAP`
	* @param WERR - input array
	* @param strideWERR - stride length for `WERR`
	* @param WORK - input array
	* @param strideWORK - stride length for `WORK`
	* @param IWORK - output array
	* @param strideIWORK - stride length for `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @param pivmin - pivmin
	* @param spdiam - spdiam
	* @param twist - twist index (0-based); a value outside `[0,N-1]` selects `N-1`
	* @returns result
	*/
	( N: number, d: Float64Array, strideD: number, LLD: Float64Array, strideLLD: number, ifirst: number, ilast: number, rtol1: number, rtol2: number, offset: number, w: Float64Array, strideW: number, WGAP: Float64Array, strideWGAP: number, WERR: Float64Array, strideWERR: number, WORK: Float64Array, strideWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number, pivmin: number, spdiam: number, twist: number ): Float64Array;

	/**
	* Provides limited bisection to locate eigenvalues for more accuracy, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param LLD - input array
	* @param strideLLD - stride length for `LLD`
	* @param offsetLLD - starting index for `LLD`
	* @param ifirst - index of the first eigenvalue to refine (0-based)
	* @param ilast - index of the last eigenvalue to refine (0-based)
	* @param rtol1 - rtol1
	* @param rtol2 - rtol2
	* @param offset - starting index for ``
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `W`
	* @param WGAP - input array
	* @param strideWGAP - stride length for `WGAP`
	* @param offsetWGAP - starting index for `WGAP`
	* @param WERR - input array
	* @param strideWERR - stride length for `WERR`
	* @param offsetWERR - starting index for `WERR`
	* @param WORK - input array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @param IWORK - output array
	* @param strideIWORK - stride length for `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @param pivmin - pivmin
	* @param spdiam - spdiam
	* @param twist - twist index (0-based); a value outside `[0,N-1]` selects `N-1`
	* @returns result
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, LLD: Float64Array, strideLLD: number, offsetLLD: number, ifirst: number, ilast: number, rtol1: number, rtol2: number, offset: number, w: Float64Array, strideW: number, offsetW: number, WGAP: Float64Array, strideWGAP: number, offsetWGAP: number, WERR: Float64Array, strideWERR: number, offsetWERR: number, WORK: Float64Array, strideWORK: number, offsetWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number, pivmin: number, spdiam: number, twist: number ): Float64Array;
}

/**
* Provides limited bisection to locate eigenvalues for more accuracy
*/
declare var dlarrb: Routine;


// EXPORTS //

export = dlarrb;
