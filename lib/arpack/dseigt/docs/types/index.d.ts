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
* Interface describing `dseigt`.
*/
interface Routine {
	/**
	* Computes the eigenvalues of the current symmetric tridiagonal matrix `H` and the corresponding Ritz estimates.
	*
	* @param rnorm - residual norm of the Lanczos/Arnoldi factorization
	* @param N - order of the matrix `H`
	* @param H - symmetric tridiagonal matrix in 2-column layout (subdiagonal in column 0, diagonal in column 1)
	* @param ldh - leading dimension of `H`
	* @param eig - output array for the eigenvalues (length N)
	* @param strideEig - stride length for `eig`
	* @param bounds - output array for the Ritz estimates (length N)
	* @param strideBounds - stride length for `bounds`
	* @param workl - workspace array (length >= 3*N)
	* @param strideWorkl - stride length for `workl`
	* @returns IERR (0 if successful, otherwise the `dstqrb` error code)
	*/
	( rnorm: number, N: number, H: Float64Array, ldh: number, eig: Float64Array, strideEig: number, bounds: Float64Array, strideBounds: number, workl: Float64Array, strideWorkl: number ): number;

	/**
	* Computes the eigenvalues of the current symmetric tridiagonal matrix `H` and the corresponding Ritz estimates, using alternative indexing semantics.
	*
	* @param rnorm - residual norm of the Lanczos/Arnoldi factorization
	* @param N - order of the matrix `H`
	* @param H - symmetric tridiagonal matrix in 2-column layout (subdiagonal in column 0, diagonal in column 1)
	* @param strideH1 - stride of the first (row) dimension of `H`
	* @param strideH2 - stride of the second (column) dimension of `H`
	* @param offsetH - starting index for `H`
	* @param eig - output array for the eigenvalues (length N)
	* @param strideEig - stride length for `eig`
	* @param offsetEig - starting index for `eig`
	* @param bounds - output array for the Ritz estimates (length N)
	* @param strideBounds - stride length for `bounds`
	* @param offsetBounds - starting index for `bounds`
	* @param workl - workspace array (length >= 3*N)
	* @param strideWorkl - stride length for `workl`
	* @param offsetWorkl - starting index for `workl`
	* @returns IERR (0 if successful, otherwise the `dstqrb` error code)
	*/
	strided( rnorm: number, N: number, H: Float64Array, strideH1: number, strideH2: number, offsetH: number, eig: Float64Array, strideEig: number, offsetEig: number, bounds: Float64Array, strideBounds: number, offsetBounds: number, workl: Float64Array, strideWorkl: number, offsetWorkl: number ): number;
}

/**
* Computes the eigenvalues of the current symmetric tridiagonal matrix and the corresponding Ritz estimates for the symmetric Lanczos/Arnoldi iteration.
*/
declare var dseigt: Routine;


// EXPORTS //

export = dseigt;
