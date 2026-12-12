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
import dlanst from '../../dlanst/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dsterf from '../../dsterf/lib/base.js';
import dstebz from '../../dstebz/lib/base.js';
import dstein from '../../dstein/lib/base.js';
import dstemr from '../../dstemr/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dswap from '../../../blas/dswap/lib/base.js';
import { minnum } from '../../../util.js';


// VARIABLES //

const sqrt = Math.sqrt;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const MOUT = new Int32Array( 1 );
const NSPLIT = new Int32Array( 1 );
const TRYRAC = new Uint8Array( 1 );


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real
* symmetric tridiagonal matrix T.
*
* Eigenvalues and eigenvectors can be selected by specifying either a range
* of values or a range of indices for the desired eigenvalues.
*
* Algorithm:
* 1. Scale the matrix if the norm is outside safe range
* 2. For all eigenvalues (range `'all'`, or `'index'` with `il = 1` and `iu = N`): use dsterf (eigenvalues only) or dstemr, the MRRR algorithm (with eigenvectors)
* 3. Otherwise, or if that fails: use dstebz for eigenvalue bisection + dstein for eigenvectors
* 4. Undo scaling, sort eigenvalues and eigenvectors
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - 'no-vectors' or 'compute-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {NonNegativeInteger} N - order of the tridiagonal matrix
* @param {Float64Array} d - diagonal elements (length N), destroyed on exit
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - starting index for d
* @param {Float64Array} e - off-diagonal elements (length N-1), destroyed on exit
* @param {integer} strideE - stride for e
* @param {NonNegativeInteger} offsetE - starting index for e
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
* @param {Float64Array} WORK - workspace (length >= `max( 1, 20*N )`)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace (length >= `max( 1, 10*N )`)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} status code (0 = success)
*/
function dstevr( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	let iscale, sigma = NaN, done, itmp1, info, imax, tmp1, test, vll, vuu, jj, i, j, M;
	/** @type {('block'|'entire')} */
	let order;

	const ieeeok = ilaenv( 10, 'DSTEVR', 'N', 1, 2, 3, 4 ); // whether NaN arithmetic is IEEE-safe; OPTS 'N' is the reference's literal, not a JS option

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

	// N = 1 special case
	if ( N === 1 ) {
		if ( alleig || indeig ) {
			M = 1;
			w[ offsetW ] = d[ offsetD ];
		} else if ( valeig ) {
			if ( vl < d[ offsetD ] && vu >= d[ offsetD ] ) {
				M = 1;
				w[ offsetW ] = d[ offsetD ];
			}
		}
		if ( wantz ) {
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
	vll = vl;
	vuu = vu;

	const tnrm = dlanst( 'max', N, d, strideD, offsetD, e, strideE, offsetE );
	if ( tnrm > 0.0 && tnrm < rmin ) {
		iscale = 1;
		sigma = rmin / tnrm;
	} else if ( tnrm > rmax ) {
		iscale = 1;
		sigma = rmax / tnrm;
	}
	if ( iscale === 1 ) {
		dscal( N, sigma, d, strideD, offsetD );
		dscal( N - 1, sigma, e, strideE, offsetE );
		if ( valeig ) {
			vll = vl * sigma;
			vuu = vu * sigma;
		}
	}

	// Partition IWORK:
	const indibl = offsetIWork;
	const indisp = indibl + N;
	const indifl = indisp + N;
	const indiwo = indisp + N; // Fortran: INDIWO = INDISP + N (overlaps INDIFL)

	// If all eigenvalues are desired (RANGE = 'all', or 'index' with il = 0 and iu = N-1, 0-based) and NaN arithmetic is IEEE-safe, then call dsterf (eigenvalues only) or dstemr (with eigenvectors); if this fails, try dstebz.
	test = ( indeig && il === 0 && iu === N - 1 );
	done = false;
	if ( ( alleig || test ) && ieeeok === 1 ) {
		dcopy( N - 1, e, strideE, offsetE, WORK, 1, offsetWork );
		if ( wantz ) {
			dcopy( N, d, strideD, offsetD, WORK, 1, offsetWork + N );
			TRYRAC[ 0 ] = ( abstol <= 2.0 * N * eps ) ? 1 : 0;
			info = dstemr( jobz, 'all', N, WORK, 1, offsetWork + N, WORK, 1, offsetWork, vl, vu, il, iu, MOUT, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, N, ISUPPZ, strideISUPPZ, offsetISUPPZ, TRYRAC, WORK, 1, offsetWork + ( 2 * N ), IWORK, 1, offsetIWork );
		} else {
			dcopy( N, d, strideD, offsetD, w, strideW, offsetW );
			info = dsterf( N, w, strideW, offsetW, WORK, 1, offsetWork );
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
		info = dstebz( range, order, N, vll, vuu, il, iu, abstol, d, strideD, offsetD, e, strideE, offsetE, MOUT, NSPLIT, w, strideW, offsetW, IWORK, 1, indibl, IWORK, 1, indisp, WORK, 1, offsetWork, IWORK, 1, indiwo );
		M = MOUT[ 0 ];
		if ( wantz ) {
			info = dstein( N, d, strideD, offsetD, e, strideE, offsetE, M, w, strideW, offsetW, IWORK, 1, indibl, IWORK, 1, indisp, Z, strideZ1, strideZ2, offsetZ, WORK, 1, offsetWork, IWORK, 1, indiwo, IWORK, 1, indifl );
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
				dswap( N, Z, strideZ1, offsetZ + ( i * strideZ2 ), Z, strideZ1, offsetZ + ( j * strideZ2 ) );
			}
		}
	}

	m[ 0 ] = M;
	return info;
}


// EXPORTS //

export default dstevr;
