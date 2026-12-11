/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

import { maxnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlahqr from '../../dlahqr/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dlanv2 from '../../dlanv2/lib/base.js';
import dlarfg from '../../dlarfg/lib/base.js';
import dlarf1f from '../../dlarf1f/lib/base.js';
import dgehrd from '../../dgehrd/lib/base.js';
import dormhr from '../../dormhr/lib/base.js';
import dtrexc from '../../dtrexc/lib/base.js';
import dgemm from '../../../blas/dgemm/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

const SAFMIN = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

// Block size and T-block size of the JS dgehrd/dormhr (their optimum is `n*NB + TSIZE`):
const NB = 32;
const TSIZE = 4160;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const IFST_OUT = new Int32Array( 1 );
const ILST_OUT = new Int32Array( 1 );
const A_DLAQR23IMPL = new Float64Array( 1 );
const B_DLAQR23IMPL = new Float64Array( 1 );
const C_OUT = new Float64Array( 1 );
const D_DLAQR23IMPL = new Float64Array( 1 );
const RT1R = new Float64Array( 1 );
const RT1I = new Float64Array( 1 );
const RT2R = new Float64Array( 1 );
const RT2I = new Float64Array( 1 );
const CS = new Float64Array( 1 );
const SN = new Float64Array( 1 );
const TAU_ARR = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT) for DLAQR2 and the DGEHRD/DORMHR part of DLAQR3's.
*
* `LWKOPT = JW + max( LWK1, LWK2 )`, `JW = min( NW, KBOT-KTOP+1 )`, where LWK1 is DGEHRD's optimum for order JW and LWK2 is DORMHR's for a JW-by-JW right application; the JS callees state both as `JW*NB + TSIZE`. The reference returns 1 for `JW <= 2`.
*
* @private
* @param {integer} nw - deflation window size
* @param {integer} ktop - top of the active block (1-based)
* @param {integer} kbot - bottom of the active block (1-based)
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( nw, ktop, kbot ) {
	const jw = Math.min( nw, kbot - ktop + 1 );
	if ( jw <= 2 ) {
		return 1;
	}
	return jw + ( jw * NB ) + TSIZE;
}


// MAIN //

/**
* Performs aggressive early deflation on an upper Hessenberg matrix.
*
* DLAQR2 is the non-recursive version. It always uses DLAHQR for the
* eigenvalue computation of the deflation window.
*
* Note: KTOP and KBOT are 1-based (Fortran convention).
*
* @private
* @param {boolean} wantt - if true, fully update H for Schur form
* @param {boolean} wantz - if true, accumulate transformations in Z
* @param {NonNegativeInteger} N - order of matrix H
* @param {integer} ktop - top of the active block (0-based)
* @param {NonNegativeInteger} kbot - bottom of the active block (0-based)
* @param {NonNegativeInteger} nw - deflation window size
* @param {Float64Array} H - upper Hessenberg matrix
* @param {integer} strideH1 - stride of first dim of H
* @param {integer} strideH2 - stride of second dim of H
* @param {NonNegativeInteger} offsetH - starting index for H
* @param {integer} iloz - first row of Z to update (0-based)
* @param {integer} ihiz - last row of Z to update (0-based)
* @param {Float64Array} Z - orthogonal matrix
* @param {integer} strideZ1 - stride of first dim of Z
* @param {integer} strideZ2 - stride of second dim of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Int32Array} ns - output (length-1 array): the number of unconverged (ie approximate) eigenvalues returned in SR and SI that may be used as shifts by the calling subroutine
* @param {Int32Array} nd - output (length-1 array): the number of converged eigenvalues uncovered by this subroutine
* @param {Float64Array} SR - real parts of eigenvalues/shifts (output)
* @param {integer} strideSR - stride for SR
* @param {NonNegativeInteger} offsetSR - starting index for SR
* @param {Float64Array} SI - imaginary parts of eigenvalues/shifts (output)
* @param {integer} strideSI - stride for SI
* @param {NonNegativeInteger} offsetSI - starting index for SI
* @param {Float64Array} V - NW-by-NW workspace matrix
* @param {integer} strideV1 - stride of first dim of V
* @param {integer} strideV2 - stride of second dim of V
* @param {NonNegativeInteger} offsetV - starting index for V
* @param {integer} nh - number of columns available in T
* @param {Float64Array} T - NW-by-NH workspace matrix
* @param {integer} strideT1 - stride of first dim of T
* @param {integer} strideT2 - stride of second dim of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {integer} nv - number of rows available in WV
* @param {Float64Array} WV - NV-by-NW workspace matrix
* @param {integer} strideWV1 - stride of first dim of WV
* @param {integer} strideWV2 - stride of second dim of WV
* @param {NonNegativeInteger} offsetWV - starting index for WV
* @param {Float64Array} WORK - workspace array; length at least `2*JW` (`JW = min(nw, kbot-ktop+1)`, the reference's `2*NW`); the reference's optimum (`JW + JW*32 + 4160` for `JW > 2`) keeps DGEHRD/DORMHR blocked
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {Float64Array} `WV`
*/
function dlaqr2( wantt, wantz, N, ktop, kbot, nw, H, strideH1, strideH2, offsetH, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, ns, nd, SR, strideSR, offsetSR, SI, strideSI, offsetSI, V, strideV1, strideV2, offsetV, nh, T, strideT1, strideT2, offsetT, nv, WV, strideWV1, strideWV2, offsetWV, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len
	// ktop, kbot, iloz and ihiz are 0-based (CONVENTIONS S12); dlaqr23impl indexes 1-based, as the reference does
	const result = dlaqr23impl( null, 0, wantt, wantz, N, ktop + 1, kbot + 1, nw, H, strideH1, strideH2, offsetH, iloz + 1, ihiz + 1, Z, strideZ1, strideZ2, offsetZ, SR, strideSR, offsetSR, SI, strideSI, offsetSI, V, strideV1, strideV2, offsetV, nh, T, strideT1, strideT2, offsetT, nv, WV, strideWV1, strideWV2, offsetWV, WORK, strideWork, offsetWork );
	ns[ 0 ] = result.ns;
	nd[ 0 ] = result.nd;
	return WV;
}

/**
* Shared implementation for dlaqr2 and dlaqr3.
*
* @private
* Remaining parameters are identical to those of `dlaqr2`.
*
* @param {Function|null} dlaqr4fn - if non-null, use this for windows larger than `nmin` (dlaqr3 mode)
* @param {integer} nmin - window order above which `dlaqr4fn` computes the window's Schur form (DLAQR3's `ILAENV( 12, 'DLAQR3', ... )`); unused when `dlaqr4fn` is null, since DLAQR2 always uses DLAHQR
* @param {boolean} wantt - if true, fully update H for Schur form
* @param {boolean} wantz - if true, accumulate transformations in Z
* @param {number} N - order of matrix H
* @param {number} ktop - top of the active block (1-based)
* @param {number} kbot - bottom of the active block (1-based)
* @param {number} nw - deflation window size
* @param {Float64Array} H - upper Hessenberg matrix
* @param {number} strideH1 - stride of first dim of H
* @param {number} strideH2 - stride of second dim of H
* @param {number} offsetH - starting index for H
* @param {number} iloz - first row of Z to update (1-based)
* @param {number} ihiz - last row of Z to update (1-based)
* @param {Float64Array} Z - orthogonal matrix
* @param {number} strideZ1 - stride of first dim of Z
* @param {number} strideZ2 - stride of second dim of Z
* @param {number} offsetZ - starting index for Z
* @param {Float64Array} SR - real parts of eigenvalues/shifts (output)
* @param {number} strideSR - stride for SR
* @param {number} offsetSR - starting index for SR
* @param {Float64Array} SI - imaginary parts of eigenvalues/shifts (output)
* @param {number} strideSI - stride for SI
* @param {number} offsetSI - starting index for SI
* @param {Float64Array} V - NW-by-NW workspace matrix
* @param {number} strideV1 - stride of first dim of V
* @param {number} strideV2 - stride of second dim of V
* @param {number} offsetV - starting index for V
* @param {number} nh - number of columns available in T
* @param {Float64Array} T - NW-by-NH workspace matrix
* @param {number} strideT1 - stride of first dim of T
* @param {number} strideT2 - stride of second dim of T
* @param {number} offsetT - starting index for T
* @param {number} nv - number of rows available in WV
* @param {Float64Array} WV - NV-by-NW workspace matrix
* @param {number} strideWV1 - stride of first dim of WV
* @param {number} strideWV2 - stride of second dim of WV
* @param {number} offsetWV - starting index for WV
* @param {Float64Array} WORK - workspace array
* @param {number} strideWork - stride for WORK
* @param {number} offsetWork - starting index for WORK
* @returns {{ns: number, nd: number}} { ns, nd }
*/
function dlaqr23impl( dlaqr4fn, nmin, wantt, wantz, N, ktop, kbot, nw, H, strideH1, strideH2, offsetH, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, SR, strideSR, offsetSR, SI, strideSI, offsetSI, V, strideV1, strideV2, offsetV, nh, T, strideT1, strideT2, offsetT, nv, WV, strideWV1, strideWV2, offsetWV, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len
	const ifstOut = IFST_OUT;
	const ilstOut = ILST_OUT;
	const a = A_DLAQR23IMPL;
	const b = B_DLAQR23IMPL;
	const cOut = C_OUT;
	const d = D_DLAQR23IMPL;
	const rt1r = RT1R;
	const rt1i = RT1I;
	const rt2r = RT2R;
	const rt2i = RT2I;
	const cs = CS;
	const sn = SN;
	let trxResult, sorted, tauArr, infqr, bulge, ilst, ifst, kend, krow;
	let kcol, ltop, tau, foo, evi, evk, kln, ns, nd, aa, bb, cc, dd, s, i;
	let j, k;

	// 1-based r, c: oH + ( r * strideH1 ) + ( c * strideH2 )
	const oH = offsetH - strideH1 - strideH2;
	// 1-based r, c: oT + ( r * strideT1 ) + ( c * strideT2 )
	const oT = offsetT - strideT1 - strideT2;
	// 1-based r, c: oV + ( r * strideV1 ) + ( c * strideV2 )
	const oV = offsetV - strideV1 - strideV2;
	// 1-based r, c: oZ + ( r * strideZ1 ) + ( c * strideZ2 )
	const oZ = offsetZ - strideZ1 - strideZ2;
	// ==== Nothing to do for empty active block or empty deflation window ====
	ns = 0;
	nd = 0;
	WORK[ offsetWork ] = ONE;
	if ( ktop > kbot ) {
		return {
			'ns': ns,
			'nd': nd
		};
	}
	if ( nw < 1 ) {
		return {
			'ns': ns,
			'nd': nd
		};
	}

	// ==== Machine constants ====
	const smlnum = SAFMIN * ( N / ULP );

	// ==== Setup deflation window ====
	const jw = Math.min( nw, kbot - ktop + 1 );
	const kwtop = kbot - jw + 1;
	if ( kwtop === ktop ) {
		s = ZERO;
	} else {
		s = H[ oH + ( kwtop * strideH1 ) + ( ( kwtop - 1 ) * strideH2 ) ];
	}

	if ( kbot === kwtop ) {
		// ==== 1-by-1 deflation window ====
		SR[ offsetSR + ( kwtop - 1 ) * strideSR ] = H[ oH + ( kwtop * strideH1 ) + ( kwtop * strideH2 ) ];
		SI[ offsetSI + ( kwtop - 1 ) * strideSI ] = ZERO;
		ns = 1;
		nd = 0;
		if ( Math.abs( s ) <= maxnum( smlnum, ULP * Math.abs( H[ oH + ( kwtop * strideH1 ) + ( kwtop * strideH2 ) ] ) ) ) {
			ns = 0;
			nd = 1;
			if ( kwtop > ktop ) {
				H[ oH + ( kwtop * strideH1 ) + ( ( kwtop - 1 ) * strideH2 ) ] = ZERO;
			}
		}
		WORK[ offsetWork ] = ONE;
		return {
			'ns': ns,
			'nd': nd
		};
	}

	// ==== Convert to spike-triangular form ====
	dlacpy( 'upper', jw, jw, H, strideH1, strideH2, oH + ( kwtop * strideH1 ) + ( kwtop * strideH2 ), T, strideT1, strideT2, offsetT );
	dcopy( jw - 1, H, strideH1 + strideH2, oH + ( ( kwtop + 1 ) * strideH1 ) + ( kwtop * strideH2 ), T, strideT1 + strideT2, oT + ( 2 * strideT1 ) + strideT2 );

	dlaset( 'all', jw, jw, ZERO, ONE, V, strideV1, strideV2, offsetV );

	// Compute Schur decomposition of the deflation window
	if ( dlaqr4fn ) {
		// dlaqr3 mode: use dlaqr4 for windows larger than DLAQR3's NMIN, dlahqr for small ones
		if ( jw > nmin ) {
			// dlaqr4 takes ilo, ihi, iloz and ihiz 0-based
			infqr = dlaqr4fn( true, true, jw, 0, jw - 1, T, strideT1, strideT2, offsetT, SR, strideSR, offsetSR + ( kwtop - 1 ) * strideSR, SI, strideSI, offsetSI + ( kwtop - 1 ) * strideSI, 0, jw - 1, V, strideV1, strideV2, offsetV, WORK, strideWork, offsetWork );
		} else {
			infqr = dlahqr( true, true, jw, 0, jw - 1, T, strideT1, strideT2, offsetT, SR, strideSR, offsetSR + ( kwtop - 1 ) * strideSR, SI, strideSI, offsetSI + ( kwtop - 1 ) * strideSI, 0, jw - 1, V, strideV1, strideV2, offsetV );
		}
	} else {
		// dlaqr2 mode: always use dlahqr
		infqr = dlahqr( true, true, jw, 0, jw - 1, T, strideT1, strideT2, offsetT, SR, strideSR, offsetSR + ( kwtop - 1 ) * strideSR, SI, strideSI, offsetSI + ( kwtop - 1 ) * strideSI, 0, jw - 1, V, strideV1, strideV2, offsetV );
	}

	// ==== DTREXC needs a clean margin near the diagonal ====
	for ( j = 1; j <= jw - 3; j++ ) {
		T[ oT + ( ( j + 2 ) * strideT1 ) + ( j * strideT2 ) ] = ZERO;
		T[ oT + ( ( j + 3 ) * strideT1 ) + ( j * strideT2 ) ] = ZERO;
	}
	if ( jw > 2 ) {
		T[ oT + ( jw * strideT1 ) + ( ( jw - 2 ) * strideT2 ) ] = ZERO;
	}

	// ==== Deflation detection loop ====
	ns = jw;
	ilst = infqr + 1;

	while ( ilst <= ns ) {
		if ( ns === 1 ) {
			bulge = false;
		} else {
			bulge = T[ oT + ( ns * strideT1 ) + ( ( ns - 1 ) * strideT2 ) ] !== ZERO;
		}

		if ( !bulge ) {
			// Real eigenvalue
			foo = Math.abs( T[ oT + ( ns * strideT1 ) + ( ns * strideT2 ) ] );
			if ( foo === ZERO ) {
				foo = Math.abs( s );
			}
			if ( Math.abs( s * V[ oV + strideV1 + ( ns * strideV2 ) ] ) <= maxnum( smlnum, ULP * foo ) ) {
				ns -= 1;
			} else {
				ifst = ns;
				ifstOut[ 0 ] = ifst - 1; // dtrexc takes IFST and ILST 0-based
				ilstOut[ 0 ] = ilst - 1;
				trxResult = dtrexc( 'update', jw, T, strideT1, strideT2, offsetT, V, strideV1, strideV2, offsetV, ifstOut, ilstOut, WORK, strideWork, offsetWork );
				ilst = ilstOut[ 0 ] + 2;
			}
		} else {
			// Complex conjugate pair
			foo = Math.abs( T[ oT + ( ns * strideT1 ) + ( ns * strideT2 ) ] ) + Math.sqrt( Math.abs( T[ oT + ( ns * strideT1 ) + ( ( ns - 1 ) * strideT2 ) ] ) ) * Math.sqrt( Math.abs( T[ oT + ( ( ns - 1 ) * strideT1 ) + ( ns * strideT2 ) ] ) );
			if ( foo === ZERO ) {
				foo = Math.abs( s );
			}
			if ( maxnum( Math.abs( s * V[ oV + strideV1 + ( ns * strideV2 ) ] ), Math.abs( s * V[ oV + strideV1 + ( ( ns - 1 ) * strideV2 ) ] ) ) <= maxnum( smlnum, ULP * foo ) ) {
				ns -= 2;
			} else {
				ifst = ns;
				ifstOut[ 0 ] = ifst - 1; // dtrexc takes IFST and ILST 0-based
				ilstOut[ 0 ] = ilst - 1;
				trxResult = dtrexc( 'update', jw, T, strideT1, strideT2, offsetT, V, strideV1, strideV2, offsetV, ifstOut, ilstOut, WORK, strideWork, offsetWork );
				ilst = ilstOut[ 0 ] + 3;
			}
		}
	}

	// ==== Return to Hessenberg form ====
	if ( ns === 0 ) {
		s = ZERO;
	}

	if ( ns < jw ) {
		// ==== Sorting diagonal blocks ====
		sorted = false;
		i = ns + 1;
		while ( !sorted ) {
			sorted = true;
			kend = i - 1;
			i = infqr + 1;
			if ( i === ns ) {
				k = i + 1;
			} else if ( T[ oT + ( ( i + 1 ) * strideT1 ) + ( i * strideT2 ) ] === ZERO ) {
				k = i + 1;
			} else {
				k = i + 2;
			}

			while ( k <= kend ) {
				if ( k === i + 1 ) {
					evi = Math.abs( T[ oT + ( i * strideT1 ) + ( i * strideT2 ) ] );
				} else {
					evi = Math.abs( T[ oT + ( i * strideT1 ) + ( i * strideT2 ) ] ) + Math.sqrt( Math.abs( T[ oT + ( ( i + 1 ) * strideT1 ) + ( i * strideT2 ) ] ) ) * Math.sqrt( Math.abs( T[ oT + ( i * strideT1 ) + ( ( i + 1 ) * strideT2 ) ] ) );
				}

				if ( k === kend ) {
					evk = Math.abs( T[ oT + ( k * strideT1 ) + ( k * strideT2 ) ] );
				} else if ( T[ oT + ( ( k + 1 ) * strideT1 ) + ( k * strideT2 ) ] === ZERO ) {
					evk = Math.abs( T[ oT + ( k * strideT1 ) + ( k * strideT2 ) ] );
				} else {
					evk = Math.abs( T[ oT + ( k * strideT1 ) + ( k * strideT2 ) ] ) + Math.sqrt( Math.abs( T[ oT + ( ( k + 1 ) * strideT1 ) + ( k * strideT2 ) ] ) ) * Math.sqrt( Math.abs( T[ oT + ( k * strideT1 ) + ( ( k + 1 ) * strideT2 ) ] ) );
				}

				if ( evi >= evk ) {
					i = k;
				} else {
					sorted = false;
					ifst = i;
					ifstOut[ 0 ] = ifst - 1; // dtrexc takes IFST and ILST 0-based
					ilstOut[ 0 ] = k - 1;
					trxResult = dtrexc( 'update', jw, T, strideT1, strideT2, offsetT, V, strideV1, strideV2, offsetV, ifstOut, ilstOut, WORK, strideWork, offsetWork );
					if ( trxResult === 0 ) {
						i = ilstOut[ 0 ] + 1;
					} else {
						i = k;
					}
				}

				if ( i === kend ) {
					k = i + 1;
				} else if ( T[ oT + ( ( i + 1 ) * strideT1 ) + ( i * strideT2 ) ] === ZERO ) {
					k = i + 1;
				} else {
					k = i + 2;
				}
			}
		}
	}

	// ==== Restore shift/eigenvalue array from T ====
	i = jw;
	while ( i >= infqr + 1 ) {
		if ( i === infqr + 1 ) {
			SR[ offsetSR + ( kwtop + i - 2 ) * strideSR ] = T[ oT + ( i * strideT1 ) + ( i * strideT2 ) ];
			SI[ offsetSI + ( kwtop + i - 2 ) * strideSI ] = ZERO;
			i -= 1;
		} else if ( T[ oT + ( i * strideT1 ) + ( ( i - 1 ) * strideT2 ) ] === ZERO ) {
			SR[ offsetSR + ( kwtop + i - 2 ) * strideSR ] = T[ oT + ( i * strideT1 ) + ( i * strideT2 ) ];
			SI[ offsetSI + ( kwtop + i - 2 ) * strideSI ] = ZERO;
			i -= 1;
		} else {
			aa = T[ oT + ( ( i - 1 ) * strideT1 ) + ( ( i - 1 ) * strideT2 ) ];
			cc = T[ oT + ( i * strideT1 ) + ( ( i - 1 ) * strideT2 ) ];
			bb = T[ oT + ( ( i - 1 ) * strideT1 ) + ( i * strideT2 ) ];
			dd = T[ oT + ( i * strideT1 ) + ( i * strideT2 ) ];
			a[ 0 ] = aa;
			b[ 0 ] = bb;
			cOut[ 0 ] = cc;
			d[ 0 ] = dd;
			dlanv2( a, b, cOut, d, rt1r, rt1i, rt2r, rt2i, cs, sn );
			SR[ offsetSR + ( kwtop + i - 3 ) * strideSR ] = rt1r[ 0 ];
			SI[ offsetSI + ( kwtop + i - 3 ) * strideSI ] = rt1i[ 0 ];
			SR[ offsetSR + ( kwtop + i - 2 ) * strideSR ] = rt2r[ 0 ];
			SI[ offsetSI + ( kwtop + i - 2 ) * strideSI ] = rt2i[ 0 ];
			i -= 2;
		}
	}

	if ( ns < jw || s === ZERO ) {
		if ( ns > 1 && s !== ZERO ) {
			// ==== Reflect spike back into lower triangle ====
			// Reference: DCOPY( NS, V, LDV, WORK, 1 ) copies the first ROW
			// Of V (increment LDV = column stride), not the first column.
			dcopy( ns, V, strideV2, oV + strideV1 + strideV2, WORK, strideWork, offsetWork );
			tauArr = TAU_ARR;
			dlarfg( ns, WORK, offsetWork, WORK, strideWork, offsetWork + strideWork, tauArr, 0 );
			tau = tauArr[ 0 ];

			dlaset( 'lower', jw - 2, jw - 2, ZERO, ZERO, T, strideT1, strideT2, oT + ( 3 * strideT1 ) + strideT2 );

			dlarf1f( 'left', ns, jw, WORK, strideWork, offsetWork, tau, T, strideT1, strideT2, offsetT, WORK, strideWork, offsetWork + jw * strideWork );
			dlarf1f( 'right', ns, ns, WORK, strideWork, offsetWork, tau, T, strideT1, strideT2, offsetT, WORK, strideWork, offsetWork + jw * strideWork );
			dlarf1f( 'right', jw, ns, WORK, strideWork, offsetWork, tau, V, strideV1, strideV2, offsetV, WORK, strideWork, offsetWork + jw * strideWork );

			dgehrd( jw, 0, ns - 1, T, strideT1, strideT2, offsetT, WORK, strideWork, offsetWork, WORK, strideWork, offsetWork + jw * strideWork );
		}

		// ==== Copy updated reduced window into place ====
		if ( kwtop > 1 ) {
			H[ oH + ( kwtop * strideH1 ) + ( ( kwtop - 1 ) * strideH2 ) ] = s * V[ oV + strideV1 + strideV2 ];
		}
		dlacpy( 'upper', jw, jw, T, strideT1, strideT2, offsetT, H, strideH1, strideH2, oH + ( kwtop * strideH1 ) + ( kwtop * strideH2 ) );
		dcopy( jw - 1, T, strideT1 + strideT2, oT + ( 2 * strideT1 ) + strideT2, H, strideH1 + strideH2, oH + ( ( kwtop + 1 ) * strideH1 ) + ( kwtop * strideH2 ) );

		// ==== Accumulate orthogonal matrix ====
		if ( ns > 1 && s !== ZERO ) {
			dormhr( 'right', 'no-transpose', jw, ns, 0, ns - 1, T, strideT1, strideT2, offsetT, WORK, strideWork, offsetWork, V, strideV1, strideV2, offsetV, WORK, strideWork, offsetWork + jw * strideWork );
		}

		// ==== Update vertical slab in H ====
		if ( wantt ) {
			ltop = 1;
		} else {
			ltop = ktop;
		}
		for ( krow = ltop; krow <= kwtop - 1; krow += nv ) {
			kln = Math.min( nv, kwtop - krow );
			dgemm( 'no-transpose', 'no-transpose', kln, jw, jw, ONE, H, strideH1, strideH2, oH + ( krow * strideH1 ) + ( kwtop * strideH2 ), V, strideV1, strideV2, offsetV, ZERO, WV, strideWV1, strideWV2, offsetWV );
			dlacpy( 'all', kln, jw, WV, strideWV1, strideWV2, offsetWV, H, strideH1, strideH2, oH + ( krow * strideH1 ) + ( kwtop * strideH2 ) );
		}

		// ==== Update horizontal slab in H ====
		if ( wantt ) {
			for ( kcol = kbot + 1; kcol <= N; kcol += nh ) {
				kln = Math.min( nh, N - kcol + 1 );
				dgemm( 'transpose', 'no-transpose', jw, kln, jw, ONE, V, strideV1, strideV2, offsetV, H, strideH1, strideH2, oH + ( kwtop * strideH1 ) + ( kcol * strideH2 ), ZERO, T, strideT1, strideT2, offsetT );
				dlacpy( 'all', jw, kln, T, strideT1, strideT2, offsetT, H, strideH1, strideH2, oH + ( kwtop * strideH1 ) + ( kcol * strideH2 ) );
			}
		}

		// ==== Update vertical slab in Z ====
		if ( wantz ) {
			for ( krow = iloz; krow <= ihiz; krow += nv ) {
				kln = Math.min( nv, ihiz - krow + 1 );
				dgemm( 'no-transpose', 'no-transpose', kln, jw, jw, ONE, Z, strideZ1, strideZ2, oZ + ( krow * strideZ1 ) + ( kwtop * strideZ2 ), V, strideV1, strideV2, offsetV, ZERO, WV, strideWV1, strideWV2, offsetWV );
				dlacpy( 'all', kln, jw, WV, strideWV1, strideWV2, offsetWV, Z, strideZ1, strideZ2, oZ + ( krow * strideZ1 ) + ( kwtop * strideZ2 ) );
			}
		}
	}

	// ==== Return ====
	nd = jw - ns;
	ns -= infqr;

	return {
		'ns': ns,
		'nd': nd
	};
}


// EXPORTS //

export default dlaqr2;
export { dlaqr23impl, computeOptimalWorkSize };
