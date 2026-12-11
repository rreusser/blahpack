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
* Interface describing `dstemr`.
*/
interface Routine {
	/**
	* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm.
	*
	* @param order - storage layout of `Z`
	* @param jobz - `'no-vectors'`, eigenvalues only or `'compute-vectors'`
	* @param range - `'all'`, `'value'` eigenvalues in `vl, vu]` or `'index'`, the `il`-th through `iu`-th
	* @param N - order of the matrix
	* @param d - diagonal elements, overwritten
	* @param strideD - stride length for `d`
	* @param e - subdiagonal elements in the first `N-1` entries, overwritten
	* @param strideE - stride length for `e`
	* @param vl - lower bound of the interval, `range = 'value'`
	* @param vu - upper bound of the interval, `range = 'value'`
	* @param il - 1-based index of the smallest wanted eigenvalue, `range = 'index'`
	* @param iu - 1-based index of the largest wanted eigenvalue, `range = 'index'`
	* @param m - output, length-1 array: number of eigenvalues found
	* @param w - output eigenvalues, ascending
	* @param strideW - stride length for `w`
	* @param Z - output eigenvectors
	* @param LDZ - leading dimension of `Z`
	* @param nzc - number of columns of `Z`, or `-1` to query the minimum
	* @param ISUPPZ - output 0-based supports of the eigenvectors
	* @param strideISUPPZ - stride length for `ISUPPZ`
	* @param tryrac - input/output, length-1 array: whether to try for high relative accuracy
	* @param WORK - workspace, or `null` to allocate one
	* @param IWORK - integer workspace, or `null` to allocate one
	* @returns status code
	*/
	( order: Layout, jobz: 'no-vectors' | 'compute-vectors', range: 'all' | 'value' | 'index', N: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number, vl: number, vu: number, il: number, iu: number, m: Int32Array, w: Float64Array, strideW: number, Z: Float64Array, LDZ: number, nzc: number, ISUPPZ: Int32Array, strideISUPPZ: number, tryrac: Uint8Array, WORK: Float64Array | null, IWORK: Int32Array | null ): number;

	/**
	* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, using alternative indexing semantics.
	*
	* @param jobz - `'no-vectors'`, eigenvalues only or `'compute-vectors'`
	* @param range - `'all'`, `'value'` eigenvalues in `vl, vu]` or `'index'`, the `il`-th through `iu`-th
	* @param N - order of the matrix
	* @param d - diagonal elements, overwritten
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `d`
	* @param e - subdiagonal elements in the first `N-1` entries, overwritten
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `e`
	* @param vl - lower bound of the interval, `range = 'value'`
	* @param vu - upper bound of the interval, `range = 'value'`
	* @param il - 1-based index of the smallest wanted eigenvalue, `range = 'index'`
	* @param iu - 1-based index of the largest wanted eigenvalue, `range = 'index'`
	* @param m - output, length-1 array: number of eigenvalues found
	* @param w - output eigenvalues, ascending
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `w`
	* @param Z - output eigenvectors
	* @param strideZ1 - stride of the first dimension of `Z`
	* @param strideZ2 - stride of the second dimension of `Z`
	* @param offsetZ - starting index for `Z`
	* @param nzc - number of columns of `Z`, or `-1` to query the minimum
	* @param ISUPPZ - output 0-based supports of the eigenvectors
	* @param strideISUPPZ - stride length for `ISUPPZ`
	* @param offsetISUPPZ - starting index for `ISUPPZ`
	* @param tryrac - input/output, length-1 array: whether to try for high relative accuracy
	* @param WORK - workspace
	* @param strideWork - stride length for `WORK`, must be 1
	* @param offsetWork - starting index for `WORK`
	* @param IWORK - integer workspace
	* @param strideIWork - stride length for `IWORK`, must be 1
	* @param offsetIWork - starting index for `IWORK`
	* @returns status code
	*/
	strided( jobz: 'no-vectors' | 'compute-vectors', range: 'all' | 'value' | 'index', N: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number, vl: number, vu: number, il: number, iu: number, m: Int32Array, w: Float64Array, strideW: number, offsetW: number, Z: Float64Array, strideZ1: number, strideZ2: number, offsetZ: number, nzc: number, ISUPPZ: Int32Array, strideISUPPZ: number, offsetISUPPZ: number, tryrac: Uint8Array, WORK: Float64Array, strideWork: number, offsetWork: number, IWORK: Int32Array, strideIWork: number, offsetIWork: number ): number;
}

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm.
*/
declare var dstemr: Routine;


// EXPORTS //

export = dstemr;
