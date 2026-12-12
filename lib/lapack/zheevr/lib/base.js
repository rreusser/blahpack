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

import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlansy from '../../zlansy/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zhetrd from '../../zhetrd/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dsterf from '../../dsterf/lib/base.js';
import dstebz from '../../dstebz/lib/base.js';
import zstein from '../../zstein/lib/base.js';
import zstemr from '../../zstemr/lib/base.js';
import zunmtr from '../../zunmtr/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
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
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `max( (NB+1)*N, LWMIN )` elements, with `LWMIN = 1` for `N <= 1` and `2*N` otherwise, with `NB` the larger of the ZHETRD and ZUNMTR block sizes.
*
* @private
* @param {string} uplo - specifies whether the upper or lower triangle of `A` is stored
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	const opts = uplo.charAt( 0 ).toUpperCase();
	let nb = ilaenv( 1, 'ZHETRD', opts, N, -1, -1, -1 );
	nb = Math.max( nb, ilaenv( 1, 'ZUNMTR', opts, N, -1, -1, -1 ) );
	return Math.max( ( nb + 1 ) * N, ( N <= 1 ) ? 1 : 2 * N );
}


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a complex.
* Hermitian matrix A.
*
* Eigenvalues and eigenvectors can be selected by specifying either a range
* of values or a range of indices for the desired eigenvalues.
*
* Algorithm:
* 1. Scale the matrix if the norm is outside safe range
* 2. Reduce to tridiagonal form via zhetrd
* 3. For all eigenvalues (range `'all'`, or `'index'` with `il = 1` and `iu = N`): use dsterf (eigenvalues only) or zstemr, the MRRR algorithm (with eigenvectors)
* 4. Otherwise, or if that fails: use dstebz for eigenvalue bisection + zstein for eigenvectors
* 5. Transform eigenvectors back via zunmtr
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
* @param {Complex128Array} A - input/output Hermitian matrix (destroyed on exit)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {number} vl - lower bound of eigenvalue interval (RANGE='value')
* @param {number} vu - upper bound of eigenvalue interval (RANGE='value')
* @param {integer} il - index of smallest eigenvalue to compute (0-based, RANGE='index')
* @param {integer} iu - index of largest eigenvalue to compute (0-based, RANGE='index')
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output array for eigenvalues (length N)
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - starting index for w
* @param {Complex128Array} Z - output eigenvector matrix (N x M)
* @param {integer} strideZ1 - stride of first dimension of Z (complex elements)
* @param {integer} strideZ2 - stride of second dimension of Z (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
* @param {Int32Array} ISUPPZ - support of eigenvectors, as 0-based indices of the first and last nonzero elements of each eigenvector (length 2*M)
* @param {integer} strideISUPPZ - stride for ISUPPZ
* @param {NonNegativeInteger} offsetISUPPZ - starting index for ISUPPZ
* @param {Complex128Array} WORK - caller-provided complex workspace; requires at least `1` if `N <= 1`, else `2*N` elements from `offsetWork` (partitioned into the N Householder scalars TAU followed by the ZUNMTR workspace)
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - caller-provided real workspace; requires at least `1` if `N <= 1`, else `24*N` elements from `offsetRWork`
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @param {Int32Array} IWORK - caller-provided integer workspace; requires at least `1` if `N <= 1`, else `10*N` elements from `offsetIWork`
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} status code (0 = success)
*/
function zheevr( jobz, range, uplo, N, A, strideA1, strideA2, offsetA, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	let iscale, abstll, sigma, itmp1, info, imax, tmp1, vll, vuu, Av, Zv;
	/** @type {('block'|'entire')} */
	let order;
	let done, jj, i, j, M;

	const wantz = ( jobz === 'compute-vectors' );
	const alleig = ( range === 'all' );
	const valeig = ( range === 'value' );
	const indeig = ( range === 'index' );
	const lower = ( uplo === 'lower' );
	const ieeeok = ilaenv( 10, 'ZHEEVR', 'N', 1, 2, 3, 4 ); // whether NaN arithmetic is IEEE-safe; OPTS 'N' is the reference's literal, not a JS option

	info = 0;
	M = 0;

	// Quick return if possible
	if ( N === 0 ) {
		m[ 0 ] = 0;
		return 0;
	}

	// N = 1 special case
	if ( N === 1 ) {
		Av = reinterpret( A, 0 );
		if ( alleig || indeig ) {
			M = 1;
			w[ offsetW ] = Av[ offsetA * 2 ]; // real part of A(1,1)
		} else if ( valeig ) {
			if ( vl < Av[ offsetA * 2 ] && vu >= Av[ offsetA * 2 ] ) {
				M = 1;
				w[ offsetW ] = Av[ offsetA * 2 ];
			}
		}
		if ( wantz ) {
			Zv = reinterpret( Z, 0 );
			Zv[ offsetZ * 2 ] = 1.0;
			Zv[ offsetZ * 2 + 1 ] = 0.0;
			ISUPPZ[ offsetISUPPZ ] = 0; // 0-based (S12): the reference's ISUPPZ(1) = 1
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

	// The reference calls ZLANSY here, not ZLANHE: an imaginary part on the diagonal counts toward the norm (ticket 0168)
	const anrm = zlansy( 'max', uplo, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, offsetRWork );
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
				zdscal( N - j, sigma, A, strideA1, offsetA + ( j * strideA1 ) + ( j * strideA2 ) );
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				// Scale column j from top to diagonal: elements 0..j in column j
				zdscal( j + 1, sigma, A, strideA1, offsetA + ( j * strideA2 ) );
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

	// Partition the caller-provided complex WORK (matching reference ZHEEVR):

	// indtau: N Householder scalars (TAU) written by ZHETRD and consumed by
	// ZUNMTR; indwk: remaining complex workspace passed to ZUNMTR.
	const indtau = offsetWork;
	const indwk = indtau + ( N * strideWork );

	// Partition RWORK:
	// indrd: diagonal (N), indre: off-diagonal (N), indrdd: copy of the diagonal (N),
	// indree: copy of the off-diagonal (N), indrwk: remaining workspace
	const indrd = offsetRWork;
	const indre = indrd + N;
	const indrdd = indre + N;
	const indree = indrdd + N;
	const indrwk = indree + N;

	// Partition IWORK:
	// indibl: block indices (N), indisp: split indices (N),
	// indifl: fail indices (N), indiwo: remaining workspace
	const indibl = offsetIWork;
	const indisp = indibl + N;
	const indifl = indisp + N;
	const indiwo = indifl + N;

	// Reduce Hermitian matrix to tridiagonal form
	zhetrd( uplo, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, indrd, RWORK, strideRWork, indre, WORK, strideWork, indtau, WORK, strideWork, indwk );

	// If all eigenvalues are desired (RANGE = 'all', or 'index' with il = 0 and iu = N-1, 0-based) and NaN arithmetic is IEEE-safe, then call dsterf (eigenvalues only) or zstemr and zunmtr (with eigenvectors); if this fails, try dstebz.
	done = false;
	if ( ( alleig || ( indeig && il === 0 && iu === N - 1 ) ) && ieeeok === 1 ) {
		if ( wantz ) {
			dcopy( N - 1, RWORK, strideRWork, indre, RWORK, strideRWork, indree );
			dcopy( N, RWORK, strideRWork, indrd, RWORK, strideRWork, indrdd );
			TRYRAC[ 0 ] = ( abstol <= 2.0 * N * eps ) ? 1 : 0;
			info = zstemr( jobz, 'all', N, RWORK, strideRWork, indrdd, RWORK, strideRWork, indree, vl, vu, il, iu, MOUT, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, N, ISUPPZ, strideISUPPZ, offsetISUPPZ, TRYRAC, RWORK, strideRWork, indrwk, IWORK, strideIWork, offsetIWork );

			// Apply the unitary matrix used in the reduction to tridiagonal form to the eigenvectors
			if ( info === 0 ) {
				zunmtr( 'left', uplo, 'no-transpose', N, MOUT[ 0 ], A, strideA1, strideA2, offsetA, WORK, strideWork, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwk );
			}
		} else {
			dcopy( N, RWORK, strideRWork, indrd, w, strideW, offsetW );
			dcopy( N - 1, RWORK, strideRWork, indre, RWORK, strideRWork, indree );
			info = dsterf( N, w, strideW, offsetW, RWORK, strideRWork, indree );
		}
		if ( info === 0 ) {
			M = N;
			done = true;
		} else {
			info = 0;
		}
	}

	if ( !done ) {
		// Use dstebz for eigenvalue bisection, then zstein for the eigenvectors
		if ( wantz ) {
			order = 'block';
		} else {
			order = 'entire';
		}
		MOUT[ 0 ] = 0;
		NSPLIT[ 0 ] = 0;
		info = dstebz( range, order, N, vll, vuu, il, iu, abstll, RWORK, strideRWork, indrd, RWORK, strideRWork, indre, MOUT, NSPLIT, w, strideW, offsetW, IWORK, strideIWork, indibl, IWORK, strideIWork, indisp, RWORK, strideRWork, indrwk, IWORK, strideIWork, indiwo );
		M = MOUT[ 0 ];
		if ( wantz ) {
			info = zstein( N, RWORK, strideRWork, indrd, RWORK, strideRWork, indre, M, w, strideW, offsetW, IWORK, strideIWork, indibl, IWORK, strideIWork, indisp, Z, strideZ1, strideZ2, offsetZ, RWORK, strideRWork, indrwk, IWORK, strideIWork, indiwo, IWORK, strideIWork, indifl );

			// Apply the unitary matrix used in the reduction to tridiagonal form to the eigenvectors
			zunmtr( 'left', uplo, 'no-transpose', N, M, A, strideA1, strideA2, offsetA, WORK, strideWork, indtau, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indwk );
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
				itmp1 = IWORK[ indibl + i ];
				w[ offsetW + ( i * strideW ) ] = w[ offsetW + ( j * strideW ) ];
				IWORK[ indibl + i ] = IWORK[ indibl + j ];
				w[ offsetW + ( j * strideW ) ] = tmp1;
				IWORK[ indibl + j ] = itmp1;
				zswap( N, Z, strideZ1, offsetZ + ( i * strideZ2 ), Z, strideZ1, offsetZ + ( j * strideZ2 ) );
			}
		}
	}

	m[ 0 ] = M;
	return info;
}


// EXPORTS //

export default zheevr;
export { computeOptimalWorkSize };
