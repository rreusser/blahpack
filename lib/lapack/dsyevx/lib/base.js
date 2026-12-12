/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var, max-lines */

// MODULES //

import dlamch from '../../dlamch/lib/base.js';
import dlansy from '../../dlansy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dsytrd from '../../dsytrd/lib/base.js';
import dorgtr from '../../dorgtr/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dsteqr from '../../dsteqr/lib/base.js';
import dsterf from '../../dsterf/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dstebz from '../../dstebz/lib/base.js';
import dstein from '../../dstein/lib/base.js';
import dormtr from '../../dormtr/lib/base.js';
import dswap from '../../../blas/dswap/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import { minnum } from '../../../util.js';


// VARIABLES //

const sqrt = Math.sqrt;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const MOUT = new Int32Array( 1 );
const NSPLIT = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `1` if `N <= 1`, else `max( 8*N, (NB+3)*N )` elements, with `NB` the larger of the DSYTRD and DORMTR block sizes.
*
* @private
* @param {string} uplo - specifies whether the upper or lower triangle of `A` is stored
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	if ( N <= 1 ) {
		return 1;
	}
	const opts = uplo.charAt( 0 ).toUpperCase();
	let nb = ilaenv( 1, 'DSYTRD', opts, N, -1, -1, -1 );
	nb = Math.max( nb, ilaenv( 1, 'DORMTR', opts, N, -1, -1, -1 ) );
	return Math.max( 8 * N, ( nb + 3 ) * N );
}


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real
* symmetric matrix A.
*
* Eigenvalues and eigenvectors can be selected by specifying a range of values
* (RANGE='value') or a range of indices (RANGE='index') for the desired
* eigenvalues.
*
* Algorithm:
* 1. Scale the matrix if the norm is outside safe range
* 2. Reduce to tridiagonal form via dsytrd
* 3. If computing all eigenvalues with abstol <= 0:
*    - JOBZ='no-vectors': dsterf for eigenvalues only
*    - JOBZ='compute-vectors': dorgtr + dsteqr for eigenvalues+eigenvectors
* 4. Otherwise (selective):
*    - dstebz for selected eigenvalues by bisection
*    - dstein for eigenvectors by inverse iteration (if JOBZ='compute-vectors')
*    - dormtr to transform back to original space
* 5. Sort eigenvalues and eigenvectors, undo scaling
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - 'no-vectors' or 'compute-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Float64Array} A - input/output symmetric matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {number} vl - lower bound of eigenvalue interval (RANGE='value')
* @param {number} vu - upper bound of eigenvalue interval (RANGE='value')
* @param {integer} il - index of smallest eigenvalue to compute (0-based, RANGE='index')
* @param {integer} iu - index of largest eigenvalue to compute (0-based, RANGE='index')
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output array for eigenvalues (length N)
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - starting index for w
* @param {Float64Array} Z - output eigenvector matrix (N x N)
* @param {integer} strideZ1 - stride of first dimension of Z
* @param {integer} strideZ2 - stride of second dimension of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Float64Array} WORK - workspace (length >= `LWKMIN`: 1 when `N <= 1`, else `8*N`; optimum `max( 8*N, ( NB + 3 )*N )` with the DSYTRD/DORMTR block size `NB`)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace (length >= `5*N`, the reference's declared extent; unreferenced when `N <= 1`)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @param {Int32Array} IFAIL - output (if `jobz` computes vectors): 0-based indices of the eigenvectors that failed to converge, in the first `info` entries when `0 < info <= N`; -1 elsewhere in the first M entries (or all N when every eigenvalue is found by the QL/QR path), where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for IFAIL
* @param {NonNegativeInteger} offsetIFAIL - starting index for IFAIL
* @returns {integer} status code (0 = success)
*/
function dsyevx( jobz, range, uplo, N, A, strideA1, strideA2, offsetA, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) {
	let iscale, abstll, indwkn, nsplit, indibl = NaN, indisp, indiwo, sigma;
	let indee, itmp1, info, imax, Mout, tmp1, test, vll, vuu, jj, i, j;
	/** @type {('block'|'entire')} */
	let order;
	let M;

	const wantz = ( jobz === 'compute-vectors' );
	const alleig = ( range === 'all' );
	const valeig = ( range === 'value' );
	const indeig = ( range === 'index' );
	const lower = ( uplo === 'lower' );

	info = 0;
	M = 0;

	// Quick return if possible
	if ( N === 0 ) {
		m[ 0 ] = 0;
		return 0;
	}

	if ( N === 1 ) {
		if ( alleig || indeig ) {
			M = 1;
			w[ offsetW ] = A[ offsetA ];
		} else if ( valeig ) {
			if ( vl < A[ offsetA ] && vu >= A[ offsetA ] ) {
				M = 1;
				w[ offsetW ] = A[ offsetA ];
			}
		}
		if ( wantz && M === 1 ) {
			Z[ offsetZ ] = 1.0;
		}
		m[ 0 ] = M;
		return 0;
	}

	// Get machine constants
	const safmin = dlamch( 'safe-minimum' );
	const eps = dlamch( 'precision' );
	const smlnum = safmin / eps;
	const bignum = 1.0 / smlnum;
	const rmin = sqrt( smlnum );
	const rmax = minnum( sqrt( bignum ), 1.0 / sqrt( sqrt( safmin ) ) );

	// Scale matrix to allowable range, if necessary
	iscale = 0;
	abstll = abstol;
	vll = vl;
	vuu = vu;

	const anrm = dlansy( 'max', uplo, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork );
	sigma = 1.0;
	if ( anrm > 0.0 && anrm < rmin ) {
		iscale = 1;
		sigma = rmin / anrm;
	} else if ( anrm > rmax ) {
		iscale = 1;
		sigma = rmax / anrm;
	}

	if ( iscale === 1 ) {
		if ( lower ) {
			for ( j = 0; j < N; j++ ) {
				dscal( N - j, sigma, A, strideA1, offsetA + ( j * strideA1 ) + ( j * strideA2 ) );
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				dscal( j + 1, sigma, A, strideA1, offsetA + ( j * strideA2 ) );
			}
		}
		if ( abstol > 0.0 ) {
			abstll = abstol * sigma;
		}
		if ( valeig ) {
			vll = vl * sigma;
			vuu = vu * sigma;
		}
	}

	// Partition workspace WORK:
	// INDTAU: TAU (length N), INDE: off-diagonal (length N), INDD: diagonal (length N), INDWRK: scratch
	// Fortran uses 1-based: INDTAU=1, INDE=INDTAU+N, INDD=INDE+N, INDWRK=INDD+N
	const indtau = offsetWork;
	const inde = indtau + N;
	const indd = inde + N;
	const indwrk = indd + N;

	// Reduce to tridiagonal form
	dsytrd( uplo, N, A, strideA1, strideA2, offsetA, WORK, strideWork, indd, WORK, strideWork, inde, WORK, strideWork, indtau, WORK, strideWork, indwrk );

	// Determine if we can use the fast path

	// Fast path: computing all eigenvalues with abstol <= 0
	test = false;
	if ( indeig ) {
		if ( il === 0 && iu === N - 1 ) {
			test = true;
		}
	}

	if ( ( alleig || test ) && abstol <= 0.0 ) {
		dcopy( N, WORK, strideWork, indd, w, strideW, offsetW );
		indee = indwrk + ( 2 * N );

		if ( !wantz ) {
			dcopy( N - 1, WORK, strideWork, inde, WORK, strideWork, indee );
			info = dsterf( N, w, strideW, offsetW, WORK, strideWork, indee );
		} else {
			dlacpy( 'all', N, N, A, strideA1, strideA2, offsetA, Z, strideZ1, strideZ2, offsetZ );
			dorgtr( uplo, N, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indtau, WORK, strideWork, indwrk );
			dcopy( N - 1, WORK, strideWork, inde, WORK, strideWork, indee );
			info = dsteqr( 'update', N, w, strideW, offsetW, WORK, strideWork, indee, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwrk );
			if ( info === 0 ) {
				for ( i = 0; i < N; i++ ) {
					IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ] = -1; // -1 = none (reference: 0)
				}
			}
		}

		if ( info === 0 ) {
			M = N;
		} else {
			// If dsteqr/dsterf failed, fall through to dstebz path
			info = 0;
			M = 0; // Will be set by dstebz
		}
	}

	// If we haven't found eigenvalues yet (selective or fast path failed), use dstebz
	if ( M === 0 && info === 0 ) {
		if ( wantz ) {
			order = 'block';
		} else {
			order = 'entire';
		}

		// Integer workspace for dstebz
		indibl = offsetIWork;
		indisp = indibl + N;
		indiwo = indisp + N;

		// Allocate M and nsplit as arrays for dstebz output
		Mout = MOUT;
		Mout[ 0 ] = 0;
		nsplit = NSPLIT;
		nsplit[ 0 ] = 0;

		info = dstebz( range, order, N, vll, vuu, il, iu, abstll, WORK, strideWork, indd, WORK, strideWork, inde, Mout, nsplit, w, strideW, offsetW, IWORK, strideIWork, indibl, IWORK, strideIWork, indisp, WORK, strideWork, indwrk, IWORK, strideIWork, indiwo);

		M = Mout[ 0 ];

		if ( wantz && M > 0 ) {
			info = dstein( N, WORK, strideWork, indd, WORK, strideWork, inde, M, w, strideW, offsetW, IWORK, strideIWork, indibl, IWORK, strideIWork, indisp, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwrk, IWORK, strideIWork, indiwo, IFAIL, strideIFAIL, offsetIFAIL);

			// Transform eigenvectors back to original space

			// Fortran: INDWKN = INDE, LLWRKN = LWORK - INDWKN + 1. The caller
			// owns the workspace (its usable length is `WORK.length - offsetWork`),
			// so no explicit length is threaded to dormtr below.
			indwkn = inde;
			dormtr( 'left', uplo, 'no-transpose', N, M, A, strideA1, strideA2, offsetA, WORK, strideWork, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwkn);
		}
	}

	// If matrix was scaled, rescale eigenvalues
	if ( iscale === 1 ) {
		if ( info === 0 ) {
			imax = M;
		} else {
			imax = info - 1;
		}
		dscal( imax, 1.0 / sigma, w, strideW, offsetW );
	}

	// Sort eigenvalues and eigenvectors by eigenvalue (ascending)
	if ( wantz ) {
		for ( j = 0; j < M - 1; j++ ) {
			i = -1;
			tmp1 = w[ offsetW + ( j * strideW ) ];
			for ( jj = j + 1; jj < M; jj++ ) {
				if ( w[ offsetW + ( jj * strideW ) ] < tmp1 ) {
					i = jj;
					tmp1 = w[ offsetW + ( jj * strideW ) ];
				}
			}

			if ( i >= 0 ) {
				itmp1 = IWORK[ indibl + i ];
				w[ offsetW + ( i * strideW ) ] = w[ offsetW + ( j * strideW ) ];
				IWORK[ indibl + i ] = IWORK[ indibl + j ];
				w[ offsetW + ( j * strideW ) ] = tmp1;
				IWORK[ indibl + j ] = itmp1;
				dswap( N, Z, strideZ1, offsetZ + ( i * strideZ2 ), Z, strideZ1, offsetZ + ( j * strideZ2 ) );
				if ( info !== 0 ) {
					itmp1 = IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ];
					IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ] = IFAIL[ offsetIFAIL + ( j * strideIFAIL ) ];
					IFAIL[ offsetIFAIL + ( j * strideIFAIL ) ] = itmp1;
				}
			}
		}
	}

	m[ 0 ] = M;
	return info;
}


// EXPORTS //

export default dsyevx;
export { computeOptimalWorkSize };
