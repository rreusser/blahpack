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

import { maxnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dlas2 from '../../dlas2/lib/base.js';
import dlascl from '../../dlascl/lib/base.js';
import dlasq2 from '../../dlasq2/lib/base.js';
import dlasrt from '../../dlasrt/lib/base.js';


// VARIABLES //

const ZERO = 0.0;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SSMIN = new Float64Array( 1 );
const SSMAX = new Float64Array( 1 );


// MAIN //

/**
* Computes all the singular values of a real upper bidiagonal matrix of
* order N. The singular values are computed to high relative accuracy,
* in the absence of denormalization, underflow, and overflow.
*
* The algorithm is the dqds procedure (differential quotient-difference
* with shifts).
*
* @private
* @param {NonNegativeInteger} N - number of rows and columns
* @param {Float64Array} d - diagonal elements of the bidiagonal matrix, length N
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - off-diagonal elements of the bidiagonal matrix in `e[0..N-2]`, length N (overwritten on exit)
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {Float64Array} WORK - workspace array of length at least 4*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {integer} info - status code (0 = success)
*/
function dlasq1( N, d, strideD, offsetD, e, strideE, offsetE, WORK, strideWork, offsetWork ) {
	const ssmin = SSMIN;
	const ssmax = SSMAX;
	let sigmx, sigmn, info, id, ie, iw, i;

	info = 0;

	if ( N < 0 ) {
		return -1;
	}
	if ( N === 0 ) {
		return 0;
	}
	if ( N === 1 ) {
		d[ offsetD ] = Math.abs( d[ offsetD ] );
		return 0;
	}
	if ( N === 2 ) {
		dlas2( d[ offsetD ], e[ offsetE ], d[ offsetD + strideD ], ssmin, ssmax );
		sigmn = ssmin[ 0 ];
		sigmx = ssmax[ 0 ];
		d[ offsetD ] = sigmx;
		d[ offsetD + strideD ] = sigmn;
		return 0;
	}

	// General case: N >= 3

	// Take absolute values of D and find max |E|
	sigmx = ZERO;
	id = offsetD;
	ie = offsetE;
	for ( i = 0; i < N - 1; i++ ) {
		d[ id ] = Math.abs( d[ id ] );
		sigmx = maxnum( sigmx, Math.abs( e[ ie ] ) );
		id += strideD;
		ie += strideE;
	}
	d[ id ] = Math.abs( d[ id ] );

	// Early return if matrix is already diagonal
	if ( sigmx === ZERO ) {
		dlasrt( 'decreasing', N, d, strideD, offsetD );
		return 0;
	}

	// Find overall maximum including D values
	id = offsetD;
	for ( i = 0; i < N; i++ ) {
		sigmx = maxnum( sigmx, d[ id ] );
		id += strideD;
	}

	// Scale
	const eps = dlamch( 'precision' );
	const safmin = dlamch( 'safe-minimum' );
	const scale = Math.sqrt( eps / safmin );

	// Copy D into odd positions and E into even positions of WORK

	// Fortran: DCOPY(N, D, 1, WORK(1), 2) — WORK(1), WORK(3), WORK(5), ...

	// Fortran: DCOPY(N-1, E, 1, WORK(2), 2) — WORK(2), WORK(4), WORK(6), ...

	// In 0-based with strides: WORK[offset+0], WORK[offset+2*stride], ...
	dcopy( N, d, strideD, offsetD, WORK, 2 * strideWork, offsetWork );
	dcopy( N - 1, e, strideE, offsetE, WORK, 2 * strideWork, offsetWork + strideWork );

	// Scale WORK(1:2*N-1) by SCALE/SIGMX

	// dlascl('general', 0, 0, SIGMX, SCALE, 2*N-1, 1, WORK, 2*N-1, IINFO)

	// This treats WORK as a (2*N-1)-by-1 matrix in column-major order

	// strideA1 = strideWork, strideA2 = (2*N-1)*strideWork (column stride, but 1 column so irrelevant)
	dlascl( 'general', 0, 0, sigmx, scale, (2 * N) - 1, 1, WORK, strideWork, ( (2 * N) - 1 ) * strideWork, offsetWork );

	// Square all elements: WORK(i) = WORK(i)^2
	iw = offsetWork;
	for ( i = 0; i < (2 * N) - 1; i++ ) {
		WORK[ iw ] *= WORK[ iw ];
		iw += strideWork;
	}
	// Set WORK(2*N) = 0
	WORK[ offsetWork + (( (2 * N) - 1 ) * strideWork) ] = ZERO;

	// Call dlasq2 to compute eigenvalues of the qd array
	info = dlasq2( N, WORK, strideWork, offsetWork );

	if ( info === 0 ) {
		// Success: D(i) = sqrt(WORK(i)), then unscale
		iw = offsetWork;
		id = offsetD;
		for ( i = 0; i < N; i++ ) {
			d[ id ] = Math.sqrt( WORK[ iw ] );
			id += strideD;
			iw += strideWork;
		}
		// Unscale: dlascl('general', 0, 0, SCALE, SIGMX, N, 1, D, N, IINFO)
		dlascl( 'general', 0, 0, scale, sigmx, N, 1, d, strideD, N * strideD, offsetD );
	} else if ( info === 2 ) {
		// Convergence not achieved: extract D and E from WORK
		// D(i) = sqrt(WORK(2*i-1)), E(i) = sqrt(WORK(2*i))  [Fortran 1-based]
		// In 0-based: D(i) = sqrt(WORK(2*i)), E(i) = sqrt(WORK(2*i+1))
		id = offsetD;
		ie = offsetE;
		iw = offsetWork;
		for ( i = 0; i < N; i++ ) {
			d[ id ] = Math.sqrt( WORK[ iw ] );
			e[ ie ] = Math.sqrt( WORK[ iw + strideWork ] ); // E(N) too, as in dlasq1.f
			ie += strideE;
			id += strideD;
			iw += 2 * strideWork;
		}
		// Unscale D and E
		dlascl( 'general', 0, 0, scale, sigmx, N, 1, d, strideD, N * strideD, offsetD );
		dlascl( 'general', 0, 0, scale, sigmx, N, 1, e, strideE, N * strideE, offsetE );
	}

	return info;
}


// EXPORTS //

export default dlasq1;
