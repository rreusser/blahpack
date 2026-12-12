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

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zpotrf from '../../zpotrf/lib/base.js';
import zhegst from '../../zhegst/lib/base.js';
import zheevx from '../../zheevx/lib/base.js';
import ztrsm from '../../../blas/ztrsm/lib/base.js';
import ztrmm from '../../../blas/ztrmm/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const CONE = new Complex128( 1.0, 0.0 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `max( 1, (NB+1)*N )` elements, with `NB` the ZHETRD block size.
*
* @private
* @param {string} uplo - specifies whether the upper or lower triangle of `A` is stored
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	const opts = uplo.charAt( 0 ).toUpperCase();
	const nb = ilaenv( 1, 'ZHETRD', opts, N, -1, -1, -1 );
	return Math.max( 1, ( nb + 1 ) * N );
}


// MAIN //

/**
* Computes selected eigenvalues, and optionally, eigenvectors of a complex generalized Hermitian-definite eigenproblem, of the form A·x=λ·B·x, A·Bx=λ·x, or B·A·x=λ·x.
*
* Here A and B are assumed to be Hermitian and B is also positive definite.
* Eigenvalues and eigenvectors can be selected by specifying a range of
* values or a range of indices for the desired eigenvalues.
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {integer} itype - problem type (1, 2, or 3)
* @param {('no-vectors'|'compute-vectors')} jobz - 'compute-vectors' or 'no-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {Complex128Array} A - input/output Hermitian matrix; destroyed on exit
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (complex elements)
* @param {Complex128Array} B - Hermitian positive definite matrix; on exit, Cholesky factor
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (complex elements)
* @param {number} vl - lower bound of eigenvalue interval (range='value')
* @param {number} vu - upper bound of eigenvalue interval (range='value')
* @param {integer} il - index of smallest eigenvalue to compute (0-based, range='index')
* @param {integer} iu - index of largest eigenvalue to compute (0-based, range='index')
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output array for eigenvalues (length N)
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - starting index for w
* @param {Complex128Array} Z - output eigenvector matrix
* @param {integer} strideZ1 - stride of first dimension of Z (complex elements)
* @param {integer} strideZ2 - stride of second dimension of Z (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
* @param {Complex128Array} WORK - complex workspace
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace (length >= 7*N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @param {Int32Array} IWORK - integer workspace (length >= 5*N)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @param {Int32Array} IFAIL - output (if `jobz` computes vectors): 0-based indices of the eigenvectors that failed to converge, in the first `info` entries when `0 < info <= N`; -1 elsewhere in the first M entries (or all N when every eigenvalue is found by the QL/QR path), where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for IFAIL
* @param {NonNegativeInteger} offsetIFAIL - starting index for IFAIL
* @returns {integer} status code (0 = success)
*/
function zhegvx( itype, jobz, range, uplo, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) {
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

	const sa1 = strideA1;
	const sa2 = strideA2;
	const sb1 = strideB1;
	const sb2 = strideB2;
	const sz1 = strideZ1;
	const sz2 = strideZ2;

	// Form a Cholesky factorization of B
	info = zpotrf( uplo, N, B, sb1, sb2, offsetB );
	if ( info !== 0 ) {
		// Return N + info to indicate B is not positive definite
		return N + info;
	}

	// Transform problem to standard eigenvalue problem
	zhegst( itype, uplo, N, A, sa1, sa2, offsetA, B, sb1, sb2, offsetB );

	// Solve the standard eigenvalue problem
	info = zheevx( jobz, range, uplo, N, A, sa1, sa2, offsetA, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, sz1, sz2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL );

	if ( wantz ) {
		// Backtransform eigenvectors to the original problem
		M = m[ 0 ];
		if ( info > 0 ) {
			M = info - 1;
		}
		if ( itype === 1 || itype === 2 ) {
			// For A*x = lambda*B*x and A*B*x = lambda*x:
			// Backtransform eigenvectors: x = inv(L)^H * y or inv(U) * y
			if ( upper ) {
				trans = 'no-transpose';
			} else {
				trans = 'conjugate-transpose';
			}
			ztrsm( 'left', uplo, trans, 'non-unit', N, M, CONE,
				B, sb1, sb2, offsetB,
				Z, sz1, sz2, offsetZ
			);
		} else if ( itype === 3 ) {
			// For B*A*x = lambda*x:
			// Backtransform eigenvectors: x = L*y or U^H*y
			if ( upper ) {
				trans = 'conjugate-transpose';
			} else {
				trans = 'no-transpose';
			}
			ztrmm( 'left', uplo, trans, 'non-unit', N, M, CONE,
				B, sb1, sb2, offsetB,
				Z, sz1, sz2, offsetZ
			);
		}
	}

	return info;
}


// EXPORTS //

export default zhegvx;
export { computeOptimalWorkSize };
