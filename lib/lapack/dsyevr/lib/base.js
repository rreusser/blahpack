/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-lines */

// MODULES //

import dlamch from '../../dlamch/lib/base.js';
import dlansy from '../../dlansy/lib/base.js';
import dsytrd from '../../dsytrd/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dsterf from '../../dsterf/lib/base.js';
import dstebz from '../../dstebz/lib/base.js';
import dstein from '../../dstein/lib/base.js';
import dstemr from '../../dstemr/lib/base.js';
import dormtr from '../../dormtr/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dswap from '../../../blas/dswap/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import { minnum } from '../../../util.js';


// VARIABLES //

const sqrt = Math.sqrt;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const MOUT = new Int32Array( 1 );
const NSPLIT = new Int32Array( 1 );
const TRYRAC = new Uint8Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `max( (NB+1)*N, LWMIN )` elements, with `LWMIN = 1` for `N <= 1` and `26*N` otherwise,, with `NB` the larger of the DSYTRD and DORMTR block sizes.
*
* @private
* @param {string} uplo - specifies whether the upper or lower triangle of `A` is stored
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	const opts = uplo.charAt( 0 ).toUpperCase();
	let nb = ilaenv( 1, 'DSYTRD', opts, N, -1, -1, -1 );
	nb = Math.max( nb, ilaenv( 1, 'DORMTR', opts, N, -1, -1, -1 ) );
	return Math.max( ( nb + 1 ) * N, ( N <= 1 ) ? 1 : 26 * N );
}


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real
* symmetric matrix A.
*
* Eigenvalues and eigenvectors can be selected by specifying either a range
* of values or a range of indices for the desired eigenvalues.
*
* Algorithm:
* 1. Scale the matrix if the norm is outside safe range
* 2. Reduce to tridiagonal form via dsytrd
* 3. For all eigenvalues (range `'all'`, or `'index'` with `il = 1` and `iu = N`): use dsterf (eigenvalues only) or dstemr, the MRRR algorithm (with eigenvectors)
* 4. Otherwise, or if that fails: use dstebz for eigenvalue bisection + dstein for eigenvectors
* 5. Transform eigenvectors back via dormtr
* 6. Undo scaling, sort eigenvalues and eigenvectors
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - 'no-vectors' or 'compute-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Float64Array} A - input/output symmetric matrix (destroyed on exit)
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
* @param {Float64Array} Z - output eigenvector matrix (N x M)
* @param {integer} strideZ1 - stride of first dimension of Z
* @param {integer} strideZ2 - stride of second dimension of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Int32Array} ISUPPZ - support of eigenvectors, as 0-based indices of the first and last nonzero elements of each eigenvector (length 2*M)
* @param {integer} strideISUPPZ - stride for ISUPPZ
* @param {NonNegativeInteger} offsetISUPPZ - starting index for ISUPPZ
* @param {Float64Array} WORK - workspace (length >= `1` if `N <= 1`, else `26*N`)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace (length >= `1` if `N <= 1`, else `10*N`)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} status code (0 = success)
*/
function dsyevr( jobz, range, uplo, N, A, strideA1, strideA2, offsetA, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	let iscale, abstll, sigma, done, info, imax, tmp1, vll, vuu, jj, i, j, M;
	/** @type {('block'|'entire')} */
	let order;

	const wantz = ( jobz === 'compute-vectors' );
	const alleig = ( range === 'all' );
	const valeig = ( range === 'value' );
	const indeig = ( range === 'index' );
	const lower = ( uplo === 'lower' );
	const ieeeok = ilaenv( 10, 'DSYEVR', 'N', 1, 2, 3, 4 ); // whether NaN arithmetic is IEEE-safe; OPTS 'N' is the reference's literal, not a JS option

	info = 0;
	M = 0;

	// Quick return if possible
	if ( N === 0 ) {
		m[ 0 ] = 0;
		return 0;
	}

	// N = 1 special case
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
		if ( wantz ) {
			Z[ offsetZ ] = 1.0;
			// The support of the single eigenvector is row 0 (0-based, CONVENTIONS S12; the reference stores ISUPPZ(1) = ISUPPZ(2) = 1).
			ISUPPZ[ offsetISUPPZ ] = 0;
			ISUPPZ[ offsetISUPPZ + strideISUPPZ ] = 0;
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
				// Scale column j from diagonal downward: elements j..N-1 in column j
				dscal( N - j, sigma, A, strideA1, offsetA + ( j * strideA1 ) + ( j * strideA2 ) );
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				// Scale column j from top to diagonal: elements 0..j in column j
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

	// Partition WORK:
	// indtau: TAU (N), indd: diagonal (N), inde: off-diagonal (N),
	// inddd: copy of the diagonal (N), indee: copy of the off-diagonal (N), indwk: remaining workspace
	const indtau = offsetWork;
	const indd = indtau + N;
	const inde = indd + N;
	const inddd = inde + N;
	const indee = inddd + N;
	const indwk = indee + N;

	// Partition IWORK:
	// indibl: block indices (N), indisp: split indices (N),
	// indifl: fail indices (N), indiwo: remaining workspace
	const indibl = offsetIWork;
	const indisp = indibl + N;
	const indifl = indisp + N;
	const indiwo = indifl + N;

	// Reduce symmetric matrix to tridiagonal form: diagonal in WORK[indd..], off-diagonal in WORK[inde..], TAU in WORK[indtau..]
	dsytrd( uplo, N, A, strideA1, strideA2, offsetA, WORK, 1, indd, WORK, 1, inde, WORK, 1, indtau, WORK, 1, indwk );

	// If all eigenvalues are desired (RANGE = 'all', or 'index' with il = 0 and iu = N-1, 0-based) and NaN arithmetic is IEEE-safe, then call dsterf (eigenvalues only) or dstemr and dormtr (with eigenvectors); if this fails, try dstebz.
	done = false;
	if ( ( alleig || ( indeig && il === 0 && iu === N - 1 ) ) && ieeeok === 1 ) {
		if ( wantz ) {
			dcopy( N - 1, WORK, 1, inde, WORK, 1, indee );
			dcopy( N, WORK, 1, indd, WORK, 1, inddd );
			TRYRAC[ 0 ] = ( abstol <= 2.0 * N * eps ) ? 1 : 0;
			info = dstemr( jobz, 'all', N, WORK, 1, inddd, WORK, 1, indee, vl, vu, il, iu, MOUT, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, N, ISUPPZ, strideISUPPZ, offsetISUPPZ, TRYRAC, WORK, 1, indwk, IWORK, 1, offsetIWork );

			// Apply the orthogonal matrix used in the reduction to tridiagonal form to the eigenvectors
			if ( info === 0 ) {
				dormtr( 'left', uplo, 'no-transpose', N, MOUT[ 0 ], A, strideA1, strideA2, offsetA, WORK, 1, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, 1, inde );
			}
		} else {
			dcopy( N, WORK, 1, indd, w, strideW, offsetW );
			dcopy( N - 1, WORK, 1, inde, WORK, 1, indee );
			info = dsterf( N, w, strideW, offsetW, WORK, 1, indee );
		}
		if ( info === 0 ) {
			M = N;
			done = true;
		} else {
			info = 0;
		}
	}

	if ( !done ) {
		// Use dstebz for eigenvalue bisection, then dstein for the eigenvectors
		if ( wantz ) {
			order = 'block';
		} else {
			order = 'entire';
		}
		MOUT[ 0 ] = 0;
		NSPLIT[ 0 ] = 0;
		info = dstebz( range, order, N, vll, vuu, il, iu, abstll, WORK, 1, indd, WORK, 1, inde, MOUT, NSPLIT, w, strideW, offsetW, IWORK, 1, indibl, IWORK, 1, indisp, WORK, 1, indwk, IWORK, 1, indiwo );
		M = MOUT[ 0 ];
		if ( wantz ) {
			info = dstein( N, WORK, 1, indd, WORK, 1, inde, M, w, strideW, offsetW, IWORK, 1, indibl, IWORK, 1, indisp, Z, strideZ1, strideZ2, offsetZ, WORK, 1, indwk, IWORK, 1, indiwo, IWORK, 1, indifl );

			// Apply the orthogonal matrix used in the reduction to tridiagonal form to the eigenvectors
			dormtr( 'left', uplo, 'no-transpose', N, M, A, strideA1, strideA2, offsetA, WORK, 1, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, 1, inde );
		}
	}

	// Undo scaling if necessary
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
				w[ offsetW + ( i * strideW ) ] = w[ offsetW + ( j * strideW ) ];
				w[ offsetW + ( j * strideW ) ] = tmp1;
				dswap( N, Z, strideZ1, offsetZ + ( i * strideZ2 ), Z, strideZ1, offsetZ + ( j * strideZ2 ) );
			}
		}
	}

	m[ 0 ] = M;
	return info;
}


// EXPORTS //

export default dsyevr;
export { computeOptimalWorkSize };
