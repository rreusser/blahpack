/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import dpotrf from '../../dpotrf/lib/base.js';
import dsygst from '../../dsygst/lib/base.js';
import dsyevx from '../../dsyevx/lib/base.js';
import dtrsm from '../../../blas/dtrsm/lib/base.js';
import dtrmm from '../../../blas/dtrmm/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `max( max(1,8*N), (NB+3)*N )` elements, with `NB` the DSYTRD block size.
*
* @private
* @param {string} uplo - specifies whether the upper or lower triangle of `A` is stored
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	const opts = uplo.charAt( 0 ).toUpperCase();
	const nb = ilaenv( 1, 'DSYTRD', opts, N, -1, -1, -1 );
	return Math.max( Math.max( 1, 8 * N ), ( nb + 3 ) * N );
}


// MAIN //

/**
* Computes selected eigenvalues, and optionally, eigenvectors of a real
* generalized symmetric-definite eigenproblem, of the form
* A·x=(λ)·B·x, A·B·x=(λ)·x, or B·A·x=(λ)·x.
*
* Here A and B are assumed to be symmetric and B is also positive definite.
* Eigenvalues and eigenvectors can be selected by specifying either a range
* of values or a range of indices for the desired eigenvalues.
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {integer} itype - problem type: 1 for A*x=lambda*B*x, 2 for A*B*x=lambda*x, 3 for B*A*x=lambda*x
* @param {('no-vectors'|'compute-vectors')} jobz - 'no-vectors' or 'compute-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of the matrices A and B
* @param {Float64Array} A - input/output symmetric matrix A (destroyed on exit)
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - input/output matrix B (overwritten with Cholesky factor)
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {number} vl - lower bound of eigenvalue interval (RANGE='value')
* @param {number} vu - upper bound of eigenvalue interval (RANGE='value')
* @param {integer} il - index of smallest eigenvalue to compute (1-based, RANGE='index')
* @param {integer} iu - index of largest eigenvalue to compute (1-based, RANGE='index')
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output array for eigenvalues (length N)
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - starting index for w
* @param {Float64Array} Z - output eigenvector matrix (N x M)
* @param {integer} strideZ1 - stride of first dimension of Z
* @param {integer} strideZ2 - stride of second dimension of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Float64Array} WORK - workspace array (length >= 8*N)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace (length >= 5*N)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @param {Int32Array} IFAIL - output (if `jobz` computes vectors): 0-based indices of the eigenvectors that failed to converge, in the first `info` entries when `0 < info <= N`; -1 elsewhere in the first M entries (or all N when every eigenvalue is found by the QL/QR path), where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for IFAIL
* @param {NonNegativeInteger} offsetIFAIL - starting index for IFAIL
* @returns {integer} status code (0 = success)
*/
function dsygvx( itype, jobz, range, uplo, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) { // eslint-disable-line max-len, max-params
	let info, M;
	/** @type {TransposeOperation} */
	let trans;

	const wantz = ( jobz === 'compute-vectors' );
	const upper = ( uplo === 'upper' );

	// Quick return if possible
	m[ 0 ] = 0;
	if ( N === 0 ) {
		return 0;
	}

	// Form a Cholesky factorization of B
	info = dpotrf( uplo, N, B, strideB1, strideB2, offsetB );
	if ( info !== 0 ) {
		// INFO = N + INFO: the leading principal minor of order INFO of B
		// Is not positive definite
		return N + info;
	}

	// Transform problem to standard eigenvalue problem and solve
	dsygst( itype, uplo, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB );
	info = dsyevx( jobz, range, uplo, N, A, strideA1, strideA2, offsetA, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL );

	M = m[ 0 ];

	if ( wantz ) {
		// Backtransform eigenvectors to the original problem
		if ( info > 0 ) {
			M = info - 1;
		}

		if ( M > 0 ) {
			if ( itype === 1 || itype === 2 ) {
				// For A*x=(lambda)*B*x and A*B*x=(lambda)*x:
				// Backtransform eigenvectors: x = inv(L)^T*y or inv(U)*y
				if ( upper ) {
					trans = 'no-transpose';
				} else {
					trans = 'transpose';
				}
				dtrsm( 'left', uplo, trans, 'non-unit', N, M, 1.0, B, strideB1, strideB2, offsetB, Z, strideZ1, strideZ2, offsetZ );
			} else if ( itype === 3 ) {
				// For B*A*x=(lambda)*x:
				// Backtransform eigenvectors: x = L*y or U^T*y
				if ( upper ) {
					trans = 'transpose';
				} else {
					trans = 'no-transpose';
				}
				dtrmm( 'left', uplo, trans, 'non-unit', N, M, 1.0, B, strideB1, strideB2, offsetB, Z, strideZ1, strideZ2, offsetZ );
			}
		}
	}

	return info;
}


// EXPORTS //

export default dsygvx;
export { computeOptimalWorkSize };
