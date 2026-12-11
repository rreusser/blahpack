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
* Interface describing `dlarre`.
*/
interface Routine {
	/**
	* Computes the base representations and eigenvalue approximations for the blocks of a symmetric tridiagonal matrix
	*
	* @param range - specifies the operation type
	* @param N - number of columns
	* @param vl - vl
	* @param vu - vu
	* @param il - il
	* @param iu - iu
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param E2 - input array
	* @param strideE2 - stride length for `E2`
	* @param rtol1 - rtol1
	* @param rtol2 - rtol2
	* @param spltol - spltol
	* @param nsplit - nsplit
	* @param ISPLIT - input array
	* @param strideISPLIT - stride length for `ISPLIT`
	* @param offsetISPLIT - starting index for `ISPLIT`
	* @param M - number of rows
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param WERR - input array
	* @param strideWERR - stride length for `WERR`
	* @param WGAP - input array
	* @param strideWGAP - stride length for `WGAP`
	* @param IBLOCK - input array
	* @param strideIBLOCK - stride length for `IBLOCK`
	* @param offsetIBLOCK - starting index for `IBLOCK`
	* @param INDEXW - input array
	* @param strideINDEXW - stride length for `INDEXW`
	* @param offsetINDEXW - starting index for `INDEXW`
	* @param GERS - input array
	* @param strideGERS - stride length for `GERS`
	* @param pivmin - pivmin
	* @param WORK - input array
	* @param strideWORK - stride length for `WORK`
	* @param IWORK - output array
	* @param strideIWORK - stride length for `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @returns result
	*/
	( range: string, N: number, vl: number, vu: number, il: number, iu: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number, E2: Float64Array, strideE2: number, rtol1: number, rtol2: number, spltol: number, nsplit: number, ISPLIT: Int32Array, strideISPLIT: number, offsetISPLIT: number, M: number, w: Float64Array, strideW: number, WERR: Float64Array, strideWERR: number, WGAP: Float64Array, strideWGAP: number, IBLOCK: Int32Array, strideIBLOCK: number, offsetIBLOCK: number, INDEXW: Int32Array, strideINDEXW: number, offsetINDEXW: number, GERS: Float64Array, strideGERS: number, pivmin: number, WORK: Float64Array, strideWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number ): Float64Array;

	/**
	* Computes the base representations and eigenvalue approximations for the blocks of a symmetric tridiagonal matrix, using alternative indexing semantics.
	*
	* @param range - specifies the operation type
	* @param N - number of columns
	* @param vl - vl
	* @param vu - vu
	* @param il - il
	* @param iu - iu
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `E`
	* @param E2 - input array
	* @param strideE2 - stride of `E`
	* @param offsetE2 - starting index for `E2`
	* @param rtol1 - rtol1
	* @param rtol2 - rtol2
	* @param spltol - spltol
	* @param nsplit - nsplit
	* @param ISPLIT - input array
	* @param strideISPLIT - stride length for `ISPLIT`
	* @param offsetISPLIT - starting index for `ISPLIT`
	* @param M - number of rows
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `W`
	* @param WERR - input array
	* @param strideWERR - stride length for `WERR`
	* @param offsetWERR - starting index for `WERR`
	* @param WGAP - input array
	* @param strideWGAP - stride length for `WGAP`
	* @param offsetWGAP - starting index for `WGAP`
	* @param IBLOCK - input array
	* @param strideIBLOCK - stride length for `IBLOCK`
	* @param offsetIBLOCK - starting index for `IBLOCK`
	* @param INDEXW - input array
	* @param strideINDEXW - stride length for `INDEXW`
	* @param offsetINDEXW - starting index for `INDEXW`
	* @param GERS - input array
	* @param strideGERS - stride length for `GERS`
	* @param offsetGERS - starting index for `GERS`
	* @param pivmin - pivmin
	* @param WORK - input array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @param IWORK - output array
	* @param strideIWORK - stride length for `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @returns result
	*/
	ndarray( range: string, N: number, vl: number, vu: number, il: number, iu: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number, E2: Float64Array, strideE2: number, offsetE2: number, rtol1: number, rtol2: number, spltol: number, nsplit: number, ISPLIT: Int32Array, strideISPLIT: number, offsetISPLIT: number, M: number, w: Float64Array, strideW: number, offsetW: number, WERR: Float64Array, strideWERR: number, offsetWERR: number, WGAP: Float64Array, strideWGAP: number, offsetWGAP: number, IBLOCK: Int32Array, strideIBLOCK: number, offsetIBLOCK: number, INDEXW: Int32Array, strideINDEXW: number, offsetINDEXW: number, GERS: Float64Array, strideGERS: number, offsetGERS: number, pivmin: number, WORK: Float64Array, strideWORK: number, offsetWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number ): Float64Array;
}

/**
* Computes the base representations and eigenvalue approximations for the blocks of a symmetric tridiagonal matrix
*/
declare var dlarre: Routine;


// EXPORTS //

export = dlarre;
