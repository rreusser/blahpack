/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, max-lines, no-var */

// MODULES //

import { maxnum } from '../../../util.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dnrm2 from '../../../blas/dnrm2/lib/base.js';
import dlacn2 from './../../dlacn2/lib/base.js';
import dlacpy from './../../dlacpy/lib/base.js';
import dlamch from './../../dlamch/lib/base.js';
import dlapy2 from './../../dlapy2/lib/base.js';
import dlaqtr from './../../dlaqtr/lib/base.js';
import dtrexc from './../../dtrexc/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;

const EPS = dlamch( 'precision' );
const SMLNUM = dlamch( 'safe-minimum' ) / EPS;
const BIGNUM = ONE / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const IFST_OUT = new Int32Array( 1 );
const ILST_OUT = new Int32Array( 1 );
const SCALE_OUT = new Float64Array( 1 );
const DUMMY = new Float64Array( 1 );
const ISAVE_DTRSNA = new Int32Array( 3 );
const KASE_DTRSNA = new Int32Array( 1 );
const EST_DTRSNA = new Float64Array( 1 );


// MAIN //

/**
* Estimates reciprocal condition numbers of eigenvalues and/or the
* right eigenvectors of a real upper quasi-triangular matrix T (in
* Schur canonical form). Mirrors LAPACK's DTRSNA.
*
* @private
* @param {('eigenvalues'|'eigenvectors'|'both')} job - `'eigenvalues'`, `'eigenvectors'`, or `'both'`
* @param {('all'|'selected')} howmny - `'all'` or `'selected'`
* @param {Uint8Array} SELECT - selection mask (used if howmny=`'selected'`)
* @param {integer} strideSELECT - stride for `SELECT`
* @param {NonNegativeInteger} offsetSELECT - starting index for `SELECT`
* @param {NonNegativeInteger} N - order of T
* @param {Float64Array} T - upper quasi-triangular matrix in Schur form
* @param {integer} strideT1 - first-dimension stride of `T`
* @param {integer} strideT2 - second-dimension stride of `T`
* @param {NonNegativeInteger} offsetT - starting index for `T`
* @param {Float64Array} VL - matrix of left eigenvectors (referenced if job includes eigenvalues)
* @param {integer} strideVL1 - first-dimension stride of `VL`
* @param {integer} strideVL2 - second-dimension stride of `VL`
* @param {NonNegativeInteger} offsetVL - starting index for `VL`
* @param {Float64Array} VR - matrix of right eigenvectors (referenced if job includes eigenvalues)
* @param {integer} strideVR1 - first-dimension stride of `VR`
* @param {integer} strideVR2 - second-dimension stride of `VR`
* @param {NonNegativeInteger} offsetVR - starting index for `VR`
* @param {Float64Array} s - out: reciprocal condition numbers of eigenvalues (length mm)
* @param {integer} strideS - stride for `s`
* @param {NonNegativeInteger} offsetS - starting index for `s`
* @param {Float64Array} SEP - out: estimated reciprocal condition numbers of eigenvectors (length mm)
* @param {integer} strideSEP - stride for `SEP`
* @param {NonNegativeInteger} offsetSEP - starting index for `SEP`
* @param {NonNegativeInteger} mm - leading dimension of s/SEP
* @param {Int32Array} m - output (length-1 array): the number of elements of the arrays S and/or SEP actually used to store the estimated condition numbers
* @param {Float64Array} WORK - workspace of shape (ldwork, n+6); ldwork >= n for sep
* @param {integer} strideWork1 - first-dimension stride of `WORK`
* @param {integer} strideWork2 - second-dimension stride of `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace of length 2*(n-1)
* @param {integer} strideIWork - stride for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code (0 = success)
*/
function dtrsna( job, howmny, SELECT, strideSELECT, offsetSELECT, N, T, strideT1, strideT2, offsetT, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, s, strideS, offsetS, SEP, strideSEP, offsetSEP, mm, m, WORK, strideWork1, strideWork2, offsetWork, IWORK, strideIWork, offsetIWork ) {
	const ifstOut = IFST_OUT;
	const ilstOut = ILST_OUT;
	const scaleOut = SCALE_OUT;
	let prod1, prod2, delta, scale, pair, ifst, ilst, ierr, prod, rnrm, lnrm;
	let cond, kase, est, dex, ks, n2, nn, mu = NaN, cs, sn, mLocal, k, i, j;

	const wantbh = ( job === 'both' );
	const wants = ( job === 'eigenvalues' ) || wantbh;
	const wantsp = ( job === 'eigenvectors' ) || wantbh;
	const somcon = ( howmny === 'selected' );

	// Count selected eigenvalues/vectors (output m)
	if ( somcon ) {
		mLocal = 0;
		pair = false;
		for ( k = 1; k <= N; k++ ) {
			if ( pair ) {
				pair = false;
			} else if ( k < N ) {
				if ( T[ offsetT + ( k * strideT1 ) + ( ( k - 1 ) * strideT2 ) ] === ZERO ) {
					if ( SELECT[ offsetSELECT + ( ( k - 1 ) * strideSELECT ) ] ) {
						mLocal += 1;
					}
				} else {
					pair = true;
					if ( SELECT[ offsetSELECT + ( ( k - 1 ) * strideSELECT ) ] || SELECT[ offsetSELECT + ( k * strideSELECT ) ] ) {
						mLocal += 2;
					}
				}
			} else if ( SELECT[ offsetSELECT + ( ( N - 1 ) * strideSELECT ) ] ) {
				mLocal += 1;
			}
		}
	} else {
		mLocal = N;
	}

	// Quick returns
	if ( N === 0 ) {
		m[ 0 ] = mLocal;
		return 0;
	}
	if ( N === 1 ) {
		if ( somcon ) {
			if ( !SELECT[ offsetSELECT ] ) {
				m[ 0 ] = mLocal;
				return 0;
			}
		}
		if ( wants ) {
			s[ offsetS ] = ONE;
		}
		if ( wantsp ) {
			SEP[ offsetSEP ] = Math.abs( T[ offsetT ] );
		}
		m[ 0 ] = mLocal;
		return 0;
	}

	const dummy = DUMMY;
	dummy[ 0 ] = 0.0;
	const ISAVE = ISAVE_DTRSNA;
	ISAVE.fill( 0 );
	const KASE = KASE_DTRSNA;
	const EST = EST_DTRSNA;

	ks = 0;
	pair = false;
	for ( k = 1; k <= N; k++ ) {
		if ( pair ) {
			pair = false;
			continue;
		}
		if ( k < N ) {
			pair = ( T[ offsetT + ( k * strideT1 ) + ( ( k - 1 ) * strideT2 ) ] !== ZERO );
		}

		if ( somcon ) {
			if ( pair ) {
				if ( !SELECT[ offsetSELECT + ( ( k - 1 ) * strideSELECT ) ] && !SELECT[ offsetSELECT + ( k * strideSELECT ) ] ) {
					continue;
				}
			} else if ( !SELECT[ offsetSELECT + ( ( k - 1 ) * strideSELECT ) ] ) {
				continue;
			}
		}

		ks += 1;

		if ( wants ) {
			// ks is 1-based column index into VR/VL/s
			if ( pair ) {
				prod1 = ddot( N, VR, strideVR1, offsetVR + ( ( ks - 1 ) * strideVR2 ), VL, strideVL1, offsetVL + ( ( ks - 1 ) * strideVL2 ) );
				prod1 += ddot( N, VR, strideVR1, offsetVR + ( ks * strideVR2 ), VL, strideVL1, offsetVL + ( ks * strideVL2 ) );
				prod2 = ddot( N, VL, strideVL1, offsetVL + ( ( ks - 1 ) * strideVL2 ), VR, strideVR1, offsetVR + ( ks * strideVR2 ) );
				prod2 -= ddot( N, VL, strideVL1, offsetVL + ( ks * strideVL2 ), VR, strideVR1, offsetVR + ( ( ks - 1 ) * strideVR2 ) );
				rnrm = dlapy2( dnrm2( N, VR, strideVR1, offsetVR + ( ( ks - 1 ) * strideVR2 ) ), dnrm2( N, VR, strideVR1, offsetVR + ( ks * strideVR2 ) ) );
				lnrm = dlapy2( dnrm2( N, VL, strideVL1, offsetVL + ( ( ks - 1 ) * strideVL2 ) ), dnrm2( N, VL, strideVL1, offsetVL + ( ks * strideVL2 ) ) );
				cond = dlapy2( prod1, prod2 ) / ( rnrm * lnrm );
				s[ offsetS + ( ( ks - 1 ) * strideS ) ] = cond;
				s[ offsetS + ( ks * strideS ) ] = cond;
			} else {
				prod = ddot( N, VR, strideVR1, offsetVR + ( ( ks - 1 ) * strideVR2 ), VL, strideVL1, offsetVL + ( ( ks - 1 ) * strideVL2 ) );
				rnrm = dnrm2( N, VR, strideVR1, offsetVR + ( ( ks - 1 ) * strideVR2 ) );
				lnrm = dnrm2( N, VL, strideVL1, offsetVL + ( ( ks - 1 ) * strideVL2 ) );
				s[ offsetS + ( ( ks - 1 ) * strideS ) ] = Math.abs( prod ) / ( rnrm * lnrm );
			}
		}

		if ( wantsp ) {
			// Copy T into WORK and move block k to position (1,1) via dtrexc
			dlacpy( 'all', N, N, T, strideT1, strideT2, offsetT, WORK, strideWork1, strideWork2, offsetWork );
			ifst = k;
			ilst = 1;
			ifstOut[ 0 ] = ifst - 1; // dtrexc takes IFST and ILST 0-based
			ilstOut[ 0 ] = ilst - 1;
			dex = dtrexc( 'none', N, WORK, strideWork1, strideWork2, offsetWork, dummy, 1, 1, 0, ifstOut, ilstOut, WORK, 1, offsetWork + ( N * strideWork2 ) );
			ierr = dex;

			if ( ierr === 1 || ierr === 2 ) {
				scale = ONE;
				est = BIGNUM;
			} else {
				if ( WORK[ offsetWork + strideWork1 + ( 0 * strideWork2 ) ] === ZERO ) {
					// 1x1 leading block: subtract WORK(1,1) from diagonal
					for ( i = 2; i <= N; i++ ) {
						WORK[ offsetWork + ( ( i - 1 ) * strideWork1 ) + ( ( i - 1 ) * strideWork2 ) ] -= WORK[ offsetWork ];
					}
					n2 = 1;
					nn = N - 1;
				} else {
					// 2x2 leading block: reduce to 1x1 via orthogonal similarity
					mu = Math.sqrt( Math.abs( WORK[ offsetWork + strideWork2 ] ) ) * Math.sqrt( Math.abs( WORK[ offsetWork + strideWork1 ] ) );
					delta = dlapy2( mu, WORK[ offsetWork + strideWork1 ] );
					cs = mu / delta;
					sn = -WORK[ offsetWork + strideWork1 ] / delta;

					for ( j = 3; j <= N; j++ ) {
						WORK[ offsetWork + strideWork1 + ( ( j - 1 ) * strideWork2 ) ] = cs * WORK[ offsetWork + strideWork1 + ( ( j - 1 ) * strideWork2 ) ];
						WORK[ offsetWork + ( ( j - 1 ) * strideWork1 ) + ( ( j - 1 ) * strideWork2 ) ] -= WORK[ offsetWork ];
					}
					WORK[ offsetWork + strideWork1 + strideWork2 ] = ZERO;

					WORK[ offsetWork + ( N * strideWork2 ) ] = TWO * mu;
					for ( i = 2; i <= N - 1; i++ ) {
						WORK[ offsetWork + ( ( i - 1 ) * strideWork1 ) + ( N * strideWork2 ) ] = sn * WORK[ offsetWork + ( i * strideWork2 ) ];
					}
					n2 = 2;
					nn = 2 * ( N - 1 );
				}

				EST[ 0 ] = ZERO;
				KASE[ 0 ] = 0;
				scale = ONE;

				// Reverse-communication dlacn2 loop
				for ( ; ; ) {
					// WORK(1, N+2) .. stores v, WORK(1, N+4) .. stores x
					dlacn2( nn, WORK, strideWork1, offsetWork + ( ( N + 1 ) * strideWork2 ), WORK, strideWork1, offsetWork + ( ( N + 3 ) * strideWork2 ), IWORK, strideIWork, offsetIWork, EST, KASE, ISAVE, 1, 0 );
					kase = KASE[ 0 ];
					if ( kase === 0 ) {
						break;
					}
					if ( kase === 1 ) {
						if ( n2 === 1 ) {
							dex = dlaqtr( true, true, N - 1, WORK, strideWork1, strideWork2, offsetWork + strideWork1 + strideWork2, dummy, 1, 0, ZERO, scaleOut, WORK, strideWork1, offsetWork + ( ( N + 3 ) * strideWork2 ), WORK, strideWork1, offsetWork + ( ( N + 5 ) * strideWork2 ) );
						} else {
							dex = dlaqtr( true, false, N - 1, WORK, strideWork1, strideWork2, offsetWork + strideWork1 + strideWork2, WORK, strideWork1, offsetWork + ( N * strideWork2 ), mu, scaleOut, WORK, strideWork1, offsetWork + ( ( N + 3 ) * strideWork2 ), WORK, strideWork1, offsetWork + ( ( N + 5 ) * strideWork2 ) );
						}
					} else if ( n2 === 1 ) {
						dex = dlaqtr( false, true, N - 1, WORK, strideWork1, strideWork2, offsetWork + strideWork1 + strideWork2, dummy, 1, 0, ZERO, scaleOut, WORK, strideWork1, offsetWork + ( ( N + 3 ) * strideWork2 ), WORK, strideWork1, offsetWork + ( ( N + 5 ) * strideWork2 ) );
					} else {
						dex = dlaqtr( false, false, N - 1, WORK, strideWork1, strideWork2, offsetWork + strideWork1 + strideWork2, WORK, strideWork1, offsetWork + ( N * strideWork2 ), mu, scaleOut, WORK, strideWork1, offsetWork + ( ( N + 3 ) * strideWork2 ), WORK, strideWork1, offsetWork + ( ( N + 5 ) * strideWork2 ) );
					}
					scale = scaleOut[ 0 ];
				}
				est = EST[ 0 ];
			}

			SEP[ offsetSEP + ( ( ks - 1 ) * strideSEP ) ] = scale / maxnum( est, SMLNUM );
			if ( pair ) {
				SEP[ offsetSEP + ( ks * strideSEP ) ] = SEP[ offsetSEP + ( ( ks - 1 ) * strideSEP ) ];
			}
		}

		if ( pair ) {
			ks += 1;
		}
	}

	// mm is the caller-declared capacity for s/SEP (unused by the base
	// Routine but retained for signature parity with the Fortran API).
	if ( mm < 0 ) {
		m[ 0 ] = mLocal;
		return -13;
	}
	m[ 0 ] = mLocal;
	return 0;
}


// EXPORTS //

export default dtrsna;
