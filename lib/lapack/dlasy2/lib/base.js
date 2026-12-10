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
import idamax from '../../../blas/idamax/lib/base.js';
import dswap from '../../../blas/dswap/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const HALF = 0.5;
const EIGHT = 8.0;

const EPS = dlamch( 'precision' );
const SMLNUM = dlamch( 'safe-minimum' ) / EPS;

// DATA arrays (0-based)
const LOCU12 = [ 2, 3, 0, 1 ];  // Fortran: 3, 4, 1, 2
const LOCL21 = [ 1, 0, 3, 2 ];  // Fortran: 2, 1, 4, 3
const LOCU22 = [ 3, 2, 1, 0 ];  // Fortran: 4, 3, 2, 1
const XSWPIV = [ false, false, true, true ];
const BSWPIV = [ false, true, false, true ];

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const TMP = new Float64Array( 4 );
const BTMP = new Float64Array( 4 );
const JPIV = new Int32Array( 4 );
const X2 = new Float64Array( 2 );


// MAIN //

/**
* Solves the Sylvester matrix equation.
*
*   op(TL)_X + ISGN_X_op(TR) = SCALE_B
*
* where TL is N1-by-N1, TR is N2-by-N2, B is N1-by-N2, and 1 <= N1,N2 <= 2.
*
* @private
* @param {boolean} ltranl - if true, use transpose of TL
* @param {boolean} ltranr - if true, use transpose of TR
* @param {integer} isgn - +1 or -1
* @param {NonNegativeInteger} n1 - order of TL (1 or 2)
* @param {NonNegativeInteger} n2 - order of TR (1 or 2)
* @param {Float64Array} TL - N1-by-N1 matrix
* @param {integer} strideTL1 - stride of the first dimension of `TL`
* @param {integer} strideTL2 - stride of the second dimension of `TL`
* @param {NonNegativeInteger} offsetTL - starting index for `TL`
* @param {Float64Array} TR - N2-by-N2 matrix
* @param {integer} strideTR1 - stride of the first dimension of `TR`
* @param {integer} strideTR2 - stride of the second dimension of `TR`
* @param {NonNegativeInteger} offsetTR - starting index for `TR`
* @param {Float64Array} B - N1-by-N2 right-hand side
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Float64Array} scale - output: scale[0] is the scaling factor
* @param {Float64Array} X - output N1-by-N2 solution matrix
* @param {integer} strideX1 - stride of the first dimension of `X`
* @param {integer} strideX2 - stride of the second dimension of `X`
* @param {NonNegativeInteger} offsetX - starting index for `X`
* @param {Float64Array} xnorm - output: xnorm[0] is the infinity-norm of X
* @returns {integer} info (0 = success, 1 = TL and TR have too-close eigenvalues)
*/
function dlasy2( ltranl, ltranr, isgn, n1, n2, TL, strideTL1, strideTL2, offsetTL, TR, strideTR1, strideTR2, offsetTR, B, strideB1, strideB2, offsetB, scale, X, strideX1, strideX2, offsetX, xnorm ) {
	let info, smin, temp, ipsv, jpsv, xmax, tau1, btmp, bet, gam, tmp, ip, jp;
	let k, i, j;

	info = 0;

	// Quick return
	if ( n1 === 0 || n2 === 0 ) {
		return info;
	}

	const sgn = isgn;
	k = n1 + n1 + n2 - 2;

	// ---- Case k=1: N1=1, N2=1 ----
	if ( k === 1 ) {
		tau1 = TL[ offsetTL ] + sgn * TR[ offsetTR ];
		bet = Math.abs( tau1 );
		if ( bet <= SMLNUM ) {
			tau1 = SMLNUM;
			bet = SMLNUM;
			info = 1;
		}
		scale[ 0 ] = ONE;
		gam = Math.abs( B[ offsetB ] );
		if ( SMLNUM * gam > bet ) {
			scale[ 0 ] = ONE / gam;
		}
		X[ offsetX ] = ( B[ offsetB ] * scale[ 0 ] ) / tau1;
		xnorm[ 0 ] = Math.abs( X[ offsetX ] );
		return info;
	}

	// ---- Case k=2: N1=1, N2=2 ----
	if ( k === 2 ) {
		smin = maxnum(EPS * maxnum( maxnum( maxnum( maxnum( Math.abs( TL[ offsetTL ] ), Math.abs( TR[ offsetTR ] ) ), Math.abs( TR[ offsetTR + strideTR2 ] ) ), Math.abs( TR[ offsetTR + strideTR1 ] ) ), Math.abs( TR[ offsetTR + strideTR1 + strideTR2 ] ) ), SMLNUM);
		tmp = TMP;
		tmp[ 0 ] = TL[ offsetTL ] + sgn * TR[ offsetTR ];
		tmp[ 3 ] = TL[ offsetTL ] + sgn * TR[ offsetTR + strideTR1 + strideTR2 ];
		if ( ltranr ) {
			tmp[ 1 ] = sgn * TR[ offsetTR + strideTR1 ];
			tmp[ 2 ] = sgn * TR[ offsetTR + strideTR2 ];
		} else {
			tmp[ 1 ] = sgn * TR[ offsetTR + strideTR2 ];
			tmp[ 2 ] = sgn * TR[ offsetTR + strideTR1 ];
		}
		btmp = BTMP;
		btmp.fill( 0.0 );
		btmp[ 0 ] = B[ offsetB ];
		btmp[ 1 ] = B[ offsetB + strideB2 ];

		// Fall through to the 2x2 solve at label 40
		return solve2x2( tmp, btmp, smin, n1, scale, X, strideX1, strideX2, offsetX, xnorm );
	}

	// ---- Case k=3: N1=2, N2=1 ----
	if ( k === 3 ) {
		smin = maxnum(EPS * maxnum( maxnum( maxnum( maxnum( Math.abs( TR[ offsetTR ] ), Math.abs( TL[ offsetTL ] ) ), Math.abs( TL[ offsetTL + strideTL2 ] ) ), Math.abs( TL[ offsetTL + strideTL1 ] ) ), Math.abs( TL[ offsetTL + strideTL1 + strideTL2 ] ) ), SMLNUM);
		tmp = TMP;
		tmp[ 0 ] = TL[ offsetTL ] + sgn * TR[ offsetTR ];
		tmp[ 3 ] = TL[ offsetTL + strideTL1 + strideTL2 ] + sgn * TR[ offsetTR ];
		if ( ltranl ) {
			tmp[ 1 ] = TL[ offsetTL + strideTL2 ];
			tmp[ 2 ] = TL[ offsetTL + strideTL1 ];
		} else {
			tmp[ 1 ] = TL[ offsetTL + strideTL1 ];
			tmp[ 2 ] = TL[ offsetTL + strideTL2 ];
		}
		btmp = BTMP;
		btmp.fill( 0.0 );
		btmp[ 0 ] = B[ offsetB ];
		btmp[ 1 ] = B[ offsetB + strideB1 ];
		return solve2x2( tmp, btmp, smin, n1, scale, X, strideX1, strideX2, offsetX, xnorm );
	}

	// ---- Case k=4: N1=2, N2=2 ----
	smin = maxnum( maxnum( maxnum( Math.abs( TR[ offsetTR ] ), Math.abs( TR[ offsetTR + strideTR2 ] ) ), Math.abs( TR[ offsetTR + strideTR1 ] ) ), Math.abs( TR[ offsetTR + strideTR1 + strideTR2 ] ) );
	smin = maxnum( maxnum( maxnum( maxnum( smin, Math.abs( TL[ offsetTL ] ) ), Math.abs( TL[ offsetTL + strideTL2 ] ) ), Math.abs( TL[ offsetTL + strideTL1 ] ) ), Math.abs( TL[ offsetTL + strideTL1 + strideTL2 ] ) );
	smin = maxnum( EPS * smin, SMLNUM );

	btmp = BTMP;
	const t16 = new Float64Array( 16 ); // 4x4 stored column-major with stride 4

	// Zero out t16 (already zero from allocation)

	t16[ 0 ] = TL[ offsetTL ] + sgn * TR[ offsetTR ]; // T16(1,1)
	t16[ 1 + 4 ] = TL[ offsetTL + strideTL1 + strideTL2 ] + sgn * TR[ offsetTR ]; // T16(2,2)
	t16[ 2 + 2 * 4 ] = TL[ offsetTL ] + sgn * TR[ offsetTR + strideTR1 + strideTR2 ]; // T16(3,3)
	t16[ 3 + 3 * 4 ] = TL[ offsetTL + strideTL1 + strideTL2 ] + sgn * TR[ offsetTR + strideTR1 + strideTR2 ]; // T16(4,4)

	if ( ltranl ) {
		t16[ 0 + 1 * 4 ] = TL[ offsetTL + strideTL1 ]; // T16(1,2) = TL(2,1)
		t16[ 1 + 0 * 4 ] = TL[ offsetTL + strideTL2 ]; // T16(2,1) = TL(1,2)
		t16[ 2 + 3 * 4 ] = TL[ offsetTL + strideTL1 ]; // T16(3,4) = TL(2,1)
		t16[ 3 + 2 * 4 ] = TL[ offsetTL + strideTL2 ]; // T16(4,3) = TL(1,2)
	} else {
		t16[ 0 + 1 * 4 ] = TL[ offsetTL + strideTL2 ]; // T16(1,2) = TL(1,2)
		t16[ 1 + 0 * 4 ] = TL[ offsetTL + strideTL1 ]; // T16(2,1) = TL(2,1)
		t16[ 2 + 3 * 4 ] = TL[ offsetTL + strideTL2 ]; // T16(3,4) = TL(1,2)
		t16[ 3 + 2 * 4 ] = TL[ offsetTL + strideTL1 ]; // T16(4,3) = TL(2,1)
	}
	if ( ltranr ) {
		t16[ 0 + 2 * 4 ] = sgn * TR[ offsetTR + strideTR2 ]; // T16(1,3) = sgn*TR(1,2)
		t16[ 1 + 3 * 4 ] = sgn * TR[ offsetTR + strideTR2 ]; // T16(2,4) = sgn*TR(1,2)
		t16[ 2 + 0 * 4 ] = sgn * TR[ offsetTR + strideTR1 ]; // T16(3,1) = sgn*TR(2,1)
		t16[ 3 + 1 * 4 ] = sgn * TR[ offsetTR + strideTR1 ]; // T16(4,2) = sgn*TR(2,1)
	} else {
		t16[ 0 + 2 * 4 ] = sgn * TR[ offsetTR + strideTR1 ]; // T16(1,3) = sgn*TR(2,1)
		t16[ 1 + 3 * 4 ] = sgn * TR[ offsetTR + strideTR1 ]; // T16(2,4) = sgn*TR(2,1)
		t16[ 2 + 0 * 4 ] = sgn * TR[ offsetTR + strideTR2 ]; // T16(3,1) = sgn*TR(1,2)
		t16[ 3 + 1 * 4 ] = sgn * TR[ offsetTR + strideTR2 ]; // T16(4,2) = sgn*TR(1,2)
	}

	btmp[ 0 ] = B[ offsetB ];
	btmp[ 1 ] = B[ offsetB + strideB1 ];
	btmp[ 2 ] = B[ offsetB + strideB2 ];
	btmp[ 3 ] = B[ offsetB + strideB1 + strideB2 ];

	// Gaussian elimination with complete pivoting
	const jpiv = JPIV;
	jpiv.fill( 0 );

	for ( i = 0; i < 3; i++ ) {
		xmax = ZERO;
		ipsv = i;
		jpsv = i;
		for ( ip = i; ip < 4; ip++ ) {
			for ( jp = i; jp < 4; jp++ ) {
				if ( Math.abs( t16[ ip + jp * 4 ] ) >= xmax ) {
					xmax = Math.abs( t16[ ip + jp * 4 ] );
					ipsv = ip;
					jpsv = jp;
				}
			}
		}
		if ( ipsv !== i ) {
			// Swap rows ipsv and i in t16 (column-major, stride 4)
			dswap( 4, t16, 4, ipsv, t16, 4, i );
			temp = btmp[ i ];
			btmp[ i ] = btmp[ ipsv ];
			btmp[ ipsv ] = temp;
		}
		if ( jpsv !== i ) {
			// Swap columns jpsv and i in t16
			dswap( 4, t16, 1, jpsv * 4, t16, 1, i * 4 );
		}
		jpiv[ i ] = jpsv;
		if ( Math.abs( t16[ i + i * 4 ] ) < smin ) {
			info = 1;
			t16[ i + i * 4 ] = smin;
		}
		for ( j = i + 1; j < 4; j++ ) {
			t16[ j + i * 4 ] = t16[ j + i * 4 ] / t16[ i + i * 4 ];
			btmp[ j ] = btmp[ j ] - t16[ j + i * 4 ] * btmp[ i ];
			for ( k = i + 1; k < 4; k++ ) {
				t16[ j + k * 4 ] = t16[ j + k * 4 ] - t16[ j + i * 4 ] * t16[ i + k * 4 ];
			}
		}
	}
	if ( Math.abs( t16[ 3 + 3 * 4 ] ) < smin ) {
		info = 1;
		t16[ 3 + 3 * 4 ] = smin;
	}

	scale[ 0 ] = ONE;
	if ( ( EIGHT * SMLNUM ) * Math.abs( btmp[ 0 ] ) > Math.abs( t16[ 0 ] ) ||
		( EIGHT * SMLNUM ) * Math.abs( btmp[ 1 ] ) > Math.abs( t16[ 1 + 4 ] ) ||
		( EIGHT * SMLNUM ) * Math.abs( btmp[ 2 ] ) > Math.abs( t16[ 2 + 2 * 4 ] ) ||
		( EIGHT * SMLNUM ) * Math.abs( btmp[ 3 ] ) > Math.abs( t16[ 3 + 3 * 4 ] ) ) {
		scale[ 0 ] = ( ONE / EIGHT ) / maxnum( maxnum( maxnum( Math.abs( btmp[ 0 ] ), Math.abs( btmp[ 1 ] ) ), Math.abs( btmp[ 2 ] ) ), Math.abs( btmp[ 3 ] ) );
		btmp[ 0 ] *= scale[ 0 ];
		btmp[ 1 ] *= scale[ 0 ];
		btmp[ 2 ] *= scale[ 0 ];
		btmp[ 3 ] *= scale[ 0 ];
	}

	// Back substitution
	tmp = TMP;
	tmp.fill( 0.0 );
	for ( i = 0; i < 4; i++ ) {
		k = 3 - i; // 3, 2, 1, 0 (Fortran: 4, 3, 2, 1)
		temp = ONE / t16[ k + k * 4 ];
		tmp[ k ] = btmp[ k ] * temp;
		for ( j = k + 1; j < 4; j++ ) {
			tmp[ k ] = tmp[ k ] - ( temp * t16[ k + j * 4 ] ) * tmp[ j ];
		}
	}

	// Undo column pivots
	for ( i = 0; i < 3; i++ ) {
		// Fortran: DO 130 I = 1, 3; IF JPIV(4-I).NE.4-I -> swap TMP(4-I) and TMP(JPIV(4-I))
		k = 2 - i; // 2, 1, 0 (Fortran index 4-I maps to 0-based 3-I, but jpiv stored 0-based)
		if ( jpiv[ k ] !== k ) {
			temp = tmp[ k ];
			tmp[ k ] = tmp[ jpiv[ k ] ];
			tmp[ jpiv[ k ] ] = temp;
		}
	}

	X[ offsetX ] = tmp[ 0 ];
	X[ offsetX + strideX1 ] = tmp[ 1 ];
	X[ offsetX + strideX2 ] = tmp[ 2 ];
	X[ offsetX + strideX1 + strideX2 ] = tmp[ 3 ];
	xnorm[ 0 ] = maxnum(Math.abs( tmp[ 0 ] ) + Math.abs( tmp[ 2 ] ), Math.abs( tmp[ 1 ] ) + Math.abs( tmp[ 3 ] ));
	return info;
}

/**
* Solves the 2x2 linear system using partial pivoting (shared by k=2 and k=3 cases).
*
* @private
* @param {Float64Array} tmp - 4-element workspace holding the 2x2 coefficient matrix (column-major)
* @param {Float64Array} btmp - right-hand side (first two elements), overwritten during the solve
* @param {number} smin - threshold below which a pivot is perturbed to `smin`
* @param {number} n1 - order of TL (1 or 2)
* @param {Float64Array} scale - output: scale[0] is the scaling factor
* @param {Float64Array} X - output N1-by-N2 solution matrix
* @param {number} strideX1 - stride of the first dimension of `X`
* @param {number} strideX2 - stride of the second dimension of `X`
* @param {number} offsetX - starting index for `X`
* @param {Float64Array} xnorm - output: xnorm[0] is the infinity-norm of X
*/
function solve2x2( tmp, btmp, smin, n1, scale, X, strideX1, strideX2, offsetX, xnorm ) {
	let info, temp, u11, u22;

	info = 0;

	// Partial pivoting
	const ipiv = idamax( 4, tmp, 1, 0 );
	u11 = tmp[ ipiv ];
	if ( Math.abs( u11 ) <= smin ) {
		info = 1;
		u11 = smin;
	}
	const u12 = tmp[ LOCU12[ ipiv ] ];
	const l21 = tmp[ LOCL21[ ipiv ] ] / u11;
	u22 = tmp[ LOCU22[ ipiv ] ] - u12 * l21;
	const xswap = XSWPIV[ ipiv ];
	const bswap = BSWPIV[ ipiv ];
	if ( Math.abs( u22 ) <= smin ) {
		info = 1;
		u22 = smin;
	}
	if ( bswap ) {
		temp = btmp[ 1 ];
		btmp[ 1 ] = btmp[ 0 ] - l21 * temp;
		btmp[ 0 ] = temp;
	} else {
		btmp[ 1 ] -= l21 * btmp[ 0 ];
	}
	scale[ 0 ] = ONE;
	if ( ( TWO * SMLNUM ) * Math.abs( btmp[ 1 ] ) > Math.abs( u22 ) ||
		( TWO * SMLNUM ) * Math.abs( btmp[ 0 ] ) > Math.abs( u11 ) ) {
		scale[ 0 ] = HALF / maxnum( Math.abs( btmp[ 0 ] ), Math.abs( btmp[ 1 ] ) );
		btmp[ 0 ] *= scale[ 0 ];
		btmp[ 1 ] *= scale[ 0 ];
	}
	const x2 = X2;
	x2[ 1 ] = btmp[ 1 ] / u22;
	x2[ 0 ] = btmp[ 0 ] / u11 - ( u12 / u11 ) * x2[ 1 ];
	if ( xswap ) {
		temp = x2[ 1 ];
		x2[ 1 ] = x2[ 0 ];
		x2[ 0 ] = temp;
	}
	X[ offsetX ] = x2[ 0 ];
	if ( n1 === 1 ) {
		X[ offsetX + strideX2 ] = x2[ 1 ];
		xnorm[ 0 ] = Math.abs( X[ offsetX ] ) + Math.abs( X[ offsetX + strideX2 ] );
	} else {
		X[ offsetX + strideX1 ] = x2[ 1 ];
		xnorm[ 0 ] = maxnum( Math.abs( X[ offsetX ] ), Math.abs( X[ offsetX + strideX1 ] ) );
	}
	return info;
}


// EXPORTS //

export default dlasy2;
