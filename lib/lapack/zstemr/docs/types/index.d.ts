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
* Interface describing `zstemr`.
*/
interface Routine {
	/**
	* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with complex eigenvectors
	*
	* @param order - storage layout
	* @param jobz - specifies the operation type
	* @param range - specifies the operation type
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param vl - vl
	* @param vu - vu
	* @param il - il
	* @param iu - iu
	* @param M - number of rows
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param Z - input matrix
	* @param LDZ - leading dimension of `Z`
	* @param nzc - nzc
	* @param ISUPPZ - input array
	* @param strideISUPPZ - stride length for `ISUPPZ`
	* @param offsetISUPPZ - starting index for `ISUPPZ`
	* @param tryrac - tryrac
	* @param WORK - input array
	* @param strideWORK - stride length for `WORK`
	* @param IWORK - output array
	* @param strideIWORK - stride length for `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @param liwork - liwork
	* @returns result
	*/
	( order: Layout, jobz: string, range: string, N: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number, vl: number, vu: number, il: number, iu: number, M: number, w: Float64Array, strideW: number, Z: Float64Array, LDZ: number, nzc: number, ISUPPZ: Int32Array, strideISUPPZ: number, offsetISUPPZ: number, tryrac: boolean, WORK: Float64Array, strideWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number, liwork: number ): Float64Array;

	/**
	* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with complex eigenvectors, using alternative indexing semantics.
	*
	* @param jobz - specifies the operation type
	* @param range - specifies the operation type
	* @param N - number of columns
	* @param d - input array
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `D`
	* @param e - input array
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `E`
	* @param vl - vl
	* @param vu - vu
	* @param il - il
	* @param iu - iu
	* @param M - number of rows
	* @param w - input array
	* @param strideW - stride length for `w`
	* @param offsetW - starting index for `W`
	* @param Z - input matrix
	* @param strideZ1 - stride of `Z`
	* @param strideZ2 - stride of `Z`
	* @param offsetZ - starting index for `Z`
	* @param nzc - nzc
	* @param ISUPPZ - input array
	* @param strideISUPPZ - stride length for `ISUPPZ`
	* @param offsetISUPPZ - starting index for `ISUPPZ`
	* @param tryrac - tryrac
	* @param WORK - input array
	* @param strideWORK - stride length for `WORK`
	* @param offsetWORK - starting index for `WORK`
	* @param IWORK - output array
	* @param strideIWORK - stride length for `IWORK`
	* @param offsetIWORK - starting index for `IWORK`
	* @param liwork - liwork
	* @returns result
	*/
	ndarray( jobz: string, range: string, N: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number, vl: number, vu: number, il: number, iu: number, M: number, w: Float64Array, strideW: number, offsetW: number, Z: Float64Array, strideZ1: number, strideZ2: number, offsetZ: number, nzc: number, ISUPPZ: Int32Array, strideISUPPZ: number, offsetISUPPZ: number, tryrac: boolean, WORK: Float64Array, strideWORK: number, offsetWORK: number, IWORK: Int32Array, strideIWORK: number, offsetIWORK: number, liwork: number ): Float64Array;
}

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with complex eigenvectors
*/
declare var zstemr: Routine;


// EXPORTS //

export = zstemr;
