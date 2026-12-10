/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth, camelcase */

// MODULES //

import { maxnum, reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import cmplx from '../../../cmplx.js';
import zlacn2 from '../../zlacn2/lib/base.js';
import zgbtrs from '../../zgbtrs/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISAVE_ZLA_GBRCOND_X = new Int32Array( 3 );
const KASE_ZLA_GBRCOND_X = new Int32Array( 1 );
const EST_ZLA_GBRCOND_X = new Float64Array( 1 );


// MAIN //

/**
* Estimates the infinity norm condition number of `op(A)*diag(x)` for a complex general banded matrix.
*
* Uses reverse-communication norm estimation (zlacn2) combined with a pre-factored LU (zgbtrs).
* The banded matrix `AB` must have leading dimension `KL+KU+1`; the factored form `AFB`
* must have leading dimension `2*KL+KU+1` and was produced by `zgbtrf`.
*
* `WORK` must have at least `2*N` complex elements, `RWORK` at least `N` real elements.
*
* @private
* @param {TransposeOperation} trans - form of the system: `'no-transpose'` or `'conjugate-transpose'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} kl - number of subdiagonals
* @param {NonNegativeInteger} ku - number of superdiagonals
* @param {Complex128Array} AB - original banded matrix, `(KL+KU+1)` by `N`
* @param {integer} strideAB1 - stride of the first dimension of `AB` (complex elements)
* @param {integer} strideAB2 - stride of the second dimension of `AB` (complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for `AB` (complex elements)
* @param {Complex128Array} AFB - LU-factored banded matrix, `(2*KL+KU+1)` by `N`
* @param {integer} strideAFB1 - stride of the first dimension of `AFB` (complex elements)
* @param {integer} strideAFB2 - stride of the second dimension of `AFB` (complex elements)
* @param {NonNegativeInteger} offsetAFB - starting index for `AFB` (complex elements)
* @param {Int32Array} IPIV - pivot indices from `zgbtrf` (0-based)
* @param {integer} strideIPIV - stride length for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - starting index for `IPIV`
* @param {Complex128Array} x - scaling vector of length `N`
* @param {integer} strideX - stride length for `x` (complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (complex elements)
* @param {Complex128Array} WORK - complex workspace of length at least `2*N`
* @param {integer} strideWork - stride length for `WORK` (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (complex elements)
* @param {Float64Array} RWORK - real workspace of length at least `N`
* @param {integer} strideRWork - stride length for `RWORK`
* @param {NonNegativeInteger} offsetRWork - starting index for `RWORK`
* @returns {number} estimated reciprocal condition number
*/
function zla_gbrcond_x( trans, N, kl, ku, AB, strideAB1, strideAB2, offsetAB, AFB, strideAFB1, strideAFB2, offsetAFB, IPIV, strideIPIV, offsetIPIV, x, strideX, offsetX, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let ainvnm, anorm, prR, prI, aij, tmp, jlo, jhi, aR, aI, xR, xI, i, wr, wi;
	let j;

	if ( N === 0 ) {
		return 1.0;
	}

	const notrans = ( trans === 'no-transpose' );

	// Fortran KD = KU + 1 (1-based) → 0-based row offset of the diagonal in AB is `ku`.
	const kd = ku;

	// Fortran KE = KL + 1 (1-based) → 0-based row offset for the transpose branch is `kl`.
	const ke = kl;

	// Reinterpret complex arrays as Float64 views for direct re/im access.
	const av = reinterpret( AB, 0 );
	const xv = reinterpret( x, 0 );
	const wv = reinterpret( WORK, 0 );

	// Float64 strides/offsets for Complex128 views (one complex element = 2 doubles).
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const sx = strideX * 2;
	const sw = strideWork * 2;
	const sr = strideRWork;
	const oA = offsetAB * 2;
	const oW = offsetWork * 2;
	const oX = offsetX * 2;

	// Compute per-row sums `sum_j |A[i,j] * x[j]|` (CABS1) and track the infinity norm.
	anorm = 0.0;
	if ( notrans ) {
		for ( i = 0; i < N; i++ ) {
			tmp = 0.0;
			jlo = Math.max( i - kl, 0 );
			jhi = Math.min( i + ku, N - 1 );
			for ( j = jlo; j <= jhi; j++ ) {
				aij = oA + ( ( kd + i - j ) * sa1 ) + ( j * sa2 );
				aR = av[ aij ];
				aI = av[ aij + 1 ];
				xR = xv[ oX + ( j * sx ) ];
				xI = xv[ oX + ( j * sx ) + 1 ];

				// Prod = AB[i,j] * x[j]
				prR = ( aR * xR ) - ( aI * xI );
				prI = ( aR * xI ) + ( aI * xR );

				// CABS1(prod) = |Re(prod)| + |Im(prod)|
				tmp += Math.abs( prR ) + Math.abs( prI );
			}
			RWORK[ offsetRWork + ( i * sr ) ] = tmp;
			anorm = maxnum( anorm, tmp );
		}
	} else {
		for ( i = 0; i < N; i++ ) {
			tmp = 0.0;
			jlo = Math.max( i - kl, 0 );
			jhi = Math.min( i + ku, N - 1 );
			for ( j = jlo; j <= jhi; j++ ) {
				// AB(KE - I + J, I) — column index is `i`, row element depends on `j`.
				aij = oA + ( ( ke - i + j ) * sa1 ) + ( i * sa2 );
				aR = av[ aij ];
				aI = av[ aij + 1 ];
				xR = xv[ oX + ( j * sx ) ];
				xI = xv[ oX + ( j * sx ) + 1 ];

				prR = ( aR * xR ) - ( aI * xI );
				prI = ( aR * xI ) + ( aI * xR );

				tmp += Math.abs( prR ) + Math.abs( prI );
			}
			RWORK[ offsetRWork + ( i * sr ) ] = tmp;
			anorm = maxnum( anorm, tmp );
		}
	}

	// Quick return: a zero row-sum means the infinity norm is zero.
	if ( anorm === 0.0 ) {
		return 0.0;
	}

	// Allocate state for the zlacn2 reverse-communication interface.
	const ISAVE = ISAVE_ZLA_GBRCOND_X;
	ISAVE.fill( 0 );
	const KASE = KASE_ZLA_GBRCOND_X;
	const EST = EST_ZLA_GBRCOND_X;
	EST[ 0 ] = 0.0;

	ainvnm = 0.0;
	KASE[ 0 ] = 0;

	// The Fortran call is `ZLACN2(N, WORK(N+1), WORK, ...)`; V starts at `WORK[N]`, X at `WORK[0]`.
	const owN = offsetWork + ( N * strideWork );

	// Reverse-communication loop.
	while ( true ) {
		zlacn2( N, WORK, strideWork, owN, WORK, strideWork, offsetWork, EST, KASE, ISAVE, 1, 0 );

		if ( KASE[ 0 ] === 0 ) {
			break;
		}

		if ( KASE[ 0 ] === 2 ) {
			// WORK := RWORK .* WORK (pointwise, real RWORK scales complex WORK).
			for ( i = 0; i < N; i++ ) {
				tmp = RWORK[ offsetRWork + ( i * sr ) ];
				wr = wv[ oW + ( i * sw ) ];
				wi = wv[ oW + ( i * sw ) + 1 ];
				wv[ oW + ( i * sw ) ] = mixed.rmulRe( tmp, wr, wi );
				wv[ oW + ( i * sw ) + 1 ] = mixed.rmulIm( tmp, wr, wi );
			}

			if ( notrans ) {
				zgbtrs( 'no-transpose', N, kl, ku, 1, AFB, strideAFB1, strideAFB2, offsetAFB, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );
			} else {
				zgbtrs( 'conjugate-transpose', N, kl, ku, 1, AFB, strideAFB1, strideAFB2, offsetAFB, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );
			}

			// WORK := WORK ./ x (robust complex division).
			for ( i = 0; i < N; i++ ) {
				cmplx.divAt( wv, oW + ( i * sw ), wv, oW + ( i * sw ), xv, oX + ( i * sx ) );
			}
		} else {
			// KASE === 1: scale by `x^{-1}`, solve the transposed system, then multiply by row sums.
			for ( i = 0; i < N; i++ ) {
				cmplx.divAt( wv, oW + ( i * sw ), wv, oW + ( i * sw ), xv, oX + ( i * sx ) );
			}

			if ( notrans ) {
				zgbtrs( 'conjugate-transpose', N, kl, ku, 1, AFB, strideAFB1, strideAFB2, offsetAFB, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );
			} else {
				zgbtrs( 'no-transpose', N, kl, ku, 1, AFB, strideAFB1, strideAFB2, offsetAFB, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, N * strideWork, offsetWork );
			}

			for ( i = 0; i < N; i++ ) {
				tmp = RWORK[ offsetRWork + ( i * sr ) ];
				wr = wv[ oW + ( i * sw ) ];
				wi = wv[ oW + ( i * sw ) + 1 ];
				wv[ oW + ( i * sw ) ] = mixed.rmulRe( tmp, wr, wi );
				wv[ oW + ( i * sw ) + 1 ] = mixed.rmulIm( tmp, wr, wi );
			}
		}
	}

	ainvnm = EST[ 0 ];
	if ( ainvnm !== 0.0 ) {
		return 1.0 / ainvnm;
	}
	return 0.0;
}


// EXPORTS //

export default zla_gbrcond_x;
