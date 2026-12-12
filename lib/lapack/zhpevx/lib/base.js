/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var, max-lines, max-statements */

// MODULES //

import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlanhp from '../../zlanhp/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zhptrd from '../../zhptrd/lib/base.js';
import zupgtr from '../../zupgtr/lib/base.js';
import zupmtr from '../../zupmtr/lib/base.js';
import zsteqr from '../../zsteqr/lib/base.js';
import dsterf from '../../dsterf/lib/base.js';
import dstebz from '../../dstebz/lib/base.js';
import zstein from '../../zstein/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import { minnum } from '../../../util.js';


// VARIABLES //

const sqrt = Math.sqrt;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const MOUT = new Int32Array( 1 );
const NSPLIT = new Int32Array( 1 );


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a complex.
* Hermitian matrix in packed storage.
*
* Eigenvalues and eigenvectors can be selected by specifying a range of values
* (RANGE='value') or a range of indices (RANGE='index') for the desired
* eigenvalues.
*
* Algorithm: scale matrix if needed, reduce to tridiagonal form via zhptrd,
* compute eigenvalues via dsterf (no vectors) or zupgtr+zsteqr (with vectors)
* for all eigenvalues with abstol<=0, or use dstebz+zstein+zupmtr for
* selective eigenvalues, then sort and undo scaling.
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - 'no-vectors' or 'compute-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} AP - packed Hermitian matrix; on exit, overwritten by zhptrd
* @param {integer} strideAP - stride length for `AP` (complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (complex elements)
* @param {number} vl - lower bound of eigenvalue interval (RANGE='value')
* @param {number} vu - upper bound of eigenvalue interval (RANGE='value')
* @param {integer} il - index of smallest eigenvalue to compute (0-based, RANGE='index')
* @param {integer} iu - index of largest eigenvalue to compute (0-based, RANGE='index')
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output array for eigenvalues (length N)
* @param {integer} strideW - stride for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Complex128Array} Z - output eigenvector matrix (N x M, complex elements)
* @param {integer} strideZ1 - stride of first dimension of `Z` (complex elements)
* @param {integer} strideZ2 - stride of second dimension of `Z` (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `Z` (complex elements)
* @param {Complex128Array} WORK - complex workspace (length >= 2*N)
* @param {integer} strideWork - stride for `WORK` (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (complex elements)
* @param {Float64Array} RWORK - real workspace (length >= 7*N)
* @param {integer} strideRWork - stride for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @param {Int32Array} IWORK - integer workspace (length >= 5*N)
* @param {integer} strideIWork - stride for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @param {Int32Array} IFAIL - output (if `jobz` computes vectors): 0-based indices of the eigenvectors that failed to converge, in the first `info` entries when `0 < info <= N`; -1 elsewhere in the first M entries (or all N when every eigenvalue is found by the QL/QR path), where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for `IFAIL`
* @param {NonNegativeInteger} offsetIFAIL - starting index for `IFAIL`
* @returns {integer} status code (0 = success)
*/
function zhpevx( jobz, range, uplo, N, AP, strideAP, offsetAP, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) {
	let iscale, abstll, nsplit, indibl = NaN, indisp, indiwo, sigma, indee;
	/** @type {('block'|'entire')} */
	let order;
	let itmp1, info, imax, Mout, tmp1, test, vll, vuu, zv, jj, i, j, M;

	const wantz = ( jobz === 'compute-vectors' );
	const alleig = ( range === 'all' );
	const valeig = ( range === 'value' );
	const indeig = ( range === 'index' );

	info = 0;
	M = 0;

	// Quick return if possible
	if ( N === 0 ) {
		m[ 0 ] = 0;
		return 0;
	}

	if ( N === 1 ) {
		// AP(1) is complex; eigenvalue is its real part
		zv = reinterpret( AP, 0 );
		if ( alleig || indeig ) {
			M = 1;
			w[ offsetW ] = zv[ offsetAP * 2 ];
		} else if ( valeig ) {
			if ( vl < zv[ offsetAP * 2 ] && vu >= zv[ offsetAP * 2 ] ) {
				M = 1;
				w[ offsetW ] = zv[ offsetAP * 2 ];
			}
		}
		if ( wantz && M === 1 ) {
			zv = reinterpret( Z, 0 );
			zv[ offsetZ * 2 ] = 1.0;
			zv[ ( offsetZ * 2 ) + 1 ] = 0.0;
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
	if ( valeig ) {
		vll = vl;
		vuu = vu;
	} else {
		vll = 0.0;
		vuu = 0.0;
	}

	// Fortran: ANRM = ZLANHP( 'M', UPLO, N, AP, RWORK )
	const anrm = zlanhp( 'max', uplo, N, AP, strideAP, offsetAP, RWORK, strideRWork, offsetRWork );
	sigma = 1.0;
	if ( anrm > 0.0 && anrm < rmin ) {
		iscale = 1;
		sigma = rmin / anrm;
	} else if ( anrm > rmax ) {
		iscale = 1;
		sigma = rmax / anrm;
	}

	if ( iscale === 1 ) {
		// Fortran: ZDSCAL( (N*(N+1))/2, SIGMA, AP, 1 )
		zdscal( ( N * ( N + 1 ) ) / 2, sigma, AP, strideAP, offsetAP );
		if ( abstol > 0.0 ) {
			abstll = abstol * sigma;
		}
		if ( valeig ) {
			vll = vl * sigma;
			vuu = vu * sigma;
		}
	}

	// Partition real workspace RWORK:
	// Fortran 1-based: INDD=1, INDE=INDD+N, INDRWK=INDE+N
	// JS 0-based offsets:
	const indd = offsetRWork;
	const inde = indd + N;
	const indrwk = inde + N;

	// Partition complex workspace WORK:

	// Fortran 1-based: INDTAU=1, INDWRK=INDTAU+N

	// JS 0-based offsets (complex elements):
	const indtau = offsetWork;
	const indwrk = indtau + N;

	// Reduce to tridiagonal form via zhptrd

	// zhptrd( uplo, N, AP, strideAP, offsetAP, D, strideD, offsetD, E, strideE, offsetE, TAU, strideTAU, offsetTAU )
	zhptrd( uplo, N, AP, strideAP, offsetAP, RWORK, strideRWork, indd, RWORK, strideRWork, inde, WORK, strideWork, indtau );

	// Determine if we can use the fast path
	test = false;
	if ( indeig ) {
		if ( il === 0 && iu === N - 1 ) {
			test = true;
		}
	}

	if ( ( alleig || test ) && abstol <= 0.0 ) {
		dcopy( N, RWORK, strideRWork, indd, w, strideW, offsetW );
		indee = indrwk + ( 2 * N );

		if ( wantz ) {
			zupgtr( uplo, N, AP, strideAP, offsetAP, WORK, strideWork, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwrk );
			dcopy( N - 1, RWORK, strideRWork, inde, RWORK, strideRWork, indee );
			info = zsteqr( 'update', N, w, strideW, offsetW, RWORK, strideRWork, indee, Z, strideZ1, strideZ2, offsetZ, RWORK, strideRWork, indrwk );
			if ( info === 0 ) {
				for ( i = 0; i < N; i++ ) {
					IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ] = -1; // -1 = none (reference: 0)
				}
			}
		} else {
			dcopy( N - 1, RWORK, strideRWork, inde, RWORK, strideRWork, indee );
			info = dsterf( N, w, strideW, offsetW, RWORK, strideRWork, indee );
		}

		if ( info === 0 ) {
			M = N;
		} else {
			// If zsteqr/dsterf failed, fall through to dstebz path
			info = 0;
			M = 0;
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

		info = dstebz( range, order, N, vll, vuu, il, iu, abstll, RWORK, strideRWork, indd, RWORK, strideRWork, inde, Mout, nsplit, w, strideW, offsetW, IWORK, strideIWork, indibl, IWORK, strideIWork, indisp, RWORK, strideRWork, indrwk, IWORK, strideIWork, indiwo );

		M = Mout[ 0 ];

		if ( wantz && M > 0 ) {
			info = zstein( N, RWORK, strideRWork, indd, RWORK, strideRWork, inde, M, w, strideW, offsetW, IWORK, strideIWork, indibl, IWORK, strideIWork, indisp, Z, strideZ1, strideZ2, offsetZ, RWORK, strideRWork, indrwk, IWORK, strideIWork, indiwo, IFAIL, strideIFAIL, offsetIFAIL );

			// Transform eigenvectors back to original space via zupmtr

			// Fortran: INDWRK = INDTAU + N (recomputed)
			zupmtr( 'left', uplo, 'no-transpose', N, M, AP, strideAP, offsetAP, WORK, strideWork, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwrk );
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
				zswap( N, Z, strideZ1, offsetZ + ( i * strideZ2 ), Z, strideZ1, offsetZ + ( j * strideZ2 ) );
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

export default zhpevx;
