/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

// TypeScript Version: 4.1

/// <reference types="@stdlib/types"/>



/**
* Interface describing `dstqrb`.
*/
interface Routine {
	/**
	* Computes all eigenvalues and the last components of the eigenvectors of a symmetric tridiagonal matrix using the implicit QL or QR method.
	*
	* @param N - order of the matrix
	* @param d - diagonal elements of the tridiagonal matrix (length N)
	* @param strideD - stride length for `d`
	* @param e - subdiagonal elements of the tridiagonal matrix (length N-1)
	* @param strideE - stride length for `e`
	* @param Z - on exit, the last row of the orthonormal eigenvector matrix (length N)
	* @param strideZ - stride length for `Z`
	* @param WORK - workspace array (length >= 2*(N-1))
	* @param strideWork - stride length for `WORK`
	* @returns INFO (0 if successful, >0 if INFO eigenvalues did not converge)
	*/
	( N: number, d: Float64Array, strideD: number, e: Float64Array, strideE: number, Z: Float64Array, strideZ: number, WORK: Float64Array, strideWork: number ): number;

	/**
	* Computes all eigenvalues and the last components of the eigenvectors of a symmetric tridiagonal matrix using the implicit QL or QR method, using alternative indexing semantics.
	*
	* @param N - order of the matrix
	* @param d - diagonal elements of the tridiagonal matrix (length N)
	* @param strideD - stride length for `d`
	* @param offsetD - starting index for `d`
	* @param e - subdiagonal elements of the tridiagonal matrix (length N-1)
	* @param strideE - stride length for `e`
	* @param offsetE - starting index for `e`
	* @param Z - on exit, the last row of the orthonormal eigenvector matrix (length N)
	* @param strideZ - stride length for `Z`
	* @param offsetZ - starting index for `Z`
	* @param WORK - workspace array (length >= 2*(N-1))
	* @param strideWork - stride length for `WORK`
	* @param offsetWork - starting index for `WORK`
	* @returns INFO (0 if successful, >0 if INFO eigenvalues did not converge)
	*/
	strided( N: number, d: Float64Array, strideD: number, offsetD: number, e: Float64Array, strideE: number, offsetE: number, Z: Float64Array, strideZ: number, offsetZ: number, WORK: Float64Array, strideWork: number, offsetWork: number ): number;
}

/**
* Computes all eigenvalues and the last components of the eigenvectors of a symmetric tridiagonal matrix using the implicit QL or QR method.
*/
declare var dstqrb: Routine;


// EXPORTS //

export = dstqrb;
