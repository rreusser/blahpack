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
* Interface describing `zlarrv`.
*/
interface Routine {
	/**
	* Computes the eigenvectors of the tridiagonal matrix T = L*D*L^T, given L, D and approximations to its eigenvalues, as columns of a complex matrix
	*
	* @param order - storage layout
	* @param N - number of columns
	* @param vl - vl
	* @param vu - vu
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param l - input array
	* @param strideL - stride length for `l`
	* @param pivmin - pivmin
	* @param ISPLIT - input array
	* @param strideISPLIT - stride length for `ISPLIT`
	* @param offsetISPLIT - starting index for `ISPLIT`
	* @param M - number of rows
	* @param dol - index of the first eigenvector to compute (0-based)
	* @param dou - index of the last eigenvector to compute (0-based)
	* @param minrgp - minrgp
	* @param rtol1 - rtol1
	* @param rtol2 - rtol2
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
	* @param Z - input matrix
	* @param LDZ - leading dimension of `Z`
	* @param ISUPPZ - input array
	* @param strideISUPPZ - stride length for `ISUPPZ`
	* @param offsetISUPPZ - starting index for `ISUPPZ`
	* @param WORK - input array
	* @param strideWork - stride length for `WORK`
	* @param IWORK - output array
	* @param strideIWork - stride length for `IWORK`
	* @param offsetIWork - starting index for `IWORK`
	* @returns result
	*/
	( order: Layout, N: number, vl: number, vu: number, d: Float64Array, strideD: number, l: Float64Array, strideL: number, pivmin: number, ISPLIT: Int32Array, strideISPLIT: number, offsetISPLIT: number, M: number, dol: number, dou: number, minrgp: number, rtol1: number, rtol2: number, w: Float64Array, strideW: number, WERR: Float64Array, strideWERR: number, WGAP: Float64Array, strideWGAP: number, IBLOCK: Int32Array, strideIBLOCK: number, offsetIBLOCK: number, INDEXW: Int32Array, strideINDEXW: number, offsetINDEXW: number, GERS: Float64Array, strideGERS: number, Z: Float64Array, LDZ: number, ISUPPZ: Int32Array, strideISUPPZ: number, offsetISUPPZ: number, WORK: Float64Array, strideWork: number, IWORK: Int32Array, strideIWork: number, offsetIWork: number ): Float64Array;

	/**
	* Computes the eigenvectors of the tridiagonal matrix T = L*D*L^T, given L, D and approximations to its eigenvalues, as columns of a complex matrix, using alternative indexing semantics.
	*
	* @param N - number of columns
	* @param vl - vl
	* @param vu - vu
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param l - input array
	* @param strideL - stride length for `l`
	* @param offsetL - starting index for `L`
	* @param pivmin - pivmin
	* @param ISPLIT - input array
	* @param strideISPLIT - stride length for `ISPLIT`
	* @param offsetISPLIT - starting index for `ISPLIT`
	* @param M - number of rows
	* @param dol - index of the first eigenvector to compute (0-based)
	* @param dou - index of the last eigenvector to compute (0-based)
	* @param minrgp - minrgp
	* @param rtol1 - rtol1
	* @param rtol2 - rtol2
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
	* @param Z - input matrix
	* @param strideZ1 - stride of `Z`
	* @param strideZ2 - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param ISUPPZ - input array
	* @param strideISUPPZ - stride length for `ISUPPZ`
	* @param offsetISUPPZ - starting index for `ISUPPZ`
	* @param WORK - input array
	* @param strideWork - stride length for `WORK`
	* @param offsetWork - starting index for `WORK`
	* @param IWORK - output array
	* @param strideIWork - stride length for `IWORK`
	* @param offsetIWork - starting index for `IWORK`
	* @returns result
	*/
	ndarray( N: number, vl: number, vu: number, d: Float64Array, strideD: number, offsetD: number, l: Float64Array, strideL: number, offsetL: number, pivmin: number, ISPLIT: Int32Array, strideISPLIT: number, offsetISPLIT: number, M: number, dol: number, dou: number, minrgp: number, rtol1: number, rtol2: number, w: Float64Array, strideW: number, offsetW: number, WERR: Float64Array, strideWERR: number, offsetWERR: number, WGAP: Float64Array, strideWGAP: number, offsetWGAP: number, IBLOCK: Int32Array, strideIBLOCK: number, offsetIBLOCK: number, INDEXW: Int32Array, strideINDEXW: number, offsetINDEXW: number, GERS: Float64Array, strideGERS: number, offsetGERS: number, Z: Float64Array, strideZ1: number, strideZ2: number, offsetZ: number, ISUPPZ: Int32Array, strideISUPPZ: number, offsetISUPPZ: number, WORK: Float64Array, strideWork: number, offsetWork: number, IWORK: Int32Array, strideIWork: number, offsetIWork: number ): Float64Array;
}

/**
* Computes the eigenvectors of the tridiagonal matrix T = L*D*L^T, given L, D and approximations to its eigenvalues, as columns of a complex matrix
*/
declare var zlarrv: Routine;


// EXPORTS //

export = zlarrv;
