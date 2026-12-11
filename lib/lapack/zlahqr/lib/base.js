/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, no-var */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { hypot, maxnum, minnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlarfg from '../../zlarfg/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zladiv from '../../zladiv/lib/base.js';
import cmplx from '../../../cmplx.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// ZSCAL's scalar, reused: `zscal` reads `.re` and `.im` once, and a stdlib Complex128 per call cost zhseqr about 10% of its time
const SCALE = { 're': 0.0, 'im': 0.0 };

const RZERO = 0.0;
const RONE = 1.0;
const HALF = 0.5;
const DAT1 = 3.0 / 4.0;
const KEXSH = 10;

const SAFMIN = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

// Scratch for complex divisions whose result the reference keeps in a scalar:
const CDIV = new Float64Array( 2 );

// Scratch Complex128Array buffers for zladiv calls:
const ZLADIV_X = new Complex128Array( 1 );
const ZLADIV_Y = new Complex128Array( 1 );
const ZLADIV_OUT = new Complex128Array( 1 );
const ZLADIV_Xv = reinterpret( ZLADIV_X, 0 );
const ZLADIV_Yv = reinterpret( ZLADIV_Y, 0 );
const ZLADIV_OUTv = reinterpret( ZLADIV_OUT, 0 );

const VV = new Complex128Array( 2 ); // scratch, zeroed where it was allocated
const tauBuf = new Complex128Array( 1 ); // scratch, zeroed where it was allocated

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCRATCH = new Float64Array( 2 );


// FUNCTIONS //

/**
* CABS1(z) = |Re(z)| + |Im(z)|.
*
* @private
* @param {Float64Array} v - interleaved Float64 view
* @param {integer} idx - Float64 index
* @returns {number} result
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}

/**
* CABS1 of a-b (difference of two complex numbers).
*
* @private
* @param {Float64Array} v - view
* @param {integer} idxA - index of first complex number
* @param {integer} idxB - index of second complex number
* @returns {number} |Re(a-b)| + |Im(a-b)|
*/
function cabs1diff( v, idxA, idxB ) {
	return Math.abs( v[ idxA ] - v[ idxB ] ) + Math.abs( v[ idxA + 1 ] - v[ idxB + 1 ] );
}

/**
* CABS1 of a complex number given as two doubles.
*
* @private
* @param {number} re - real part
* @param {number} im - imaginary part
* @returns {number} |re| + |im|
*/
function cabs1a( re, im ) {
	return Math.abs( re ) + Math.abs( im );
}

/**
* Complex multiply: (ar+ai·i)·(br+bi·i).
*
* @private
* @param {number} ar - real part of a
* @param {number} ai - imag part of a
* @param {number} br - real part of b
* @param {number} bi - imag part of b
* @param {Float64Array} out - [re, im]
*/
function cmul( ar, ai, br, bi, out ) {
	out[ 0 ] = ar * br - ai * bi;
	out[ 1 ] = ar * bi + ai * br;
}

// MAIN //

/**
* Computes the eigenvalues and optionally the Schur factorization of an upper.
* Hessenberg matrix using the single-shift QR algorithm for complex matrices.
*
* All indices (ilo, ihi, iloz, ihiz) are 1-based (Fortran convention).
*
* @private
* @param {boolean} wantt - if true, compute full Schur form T
* @param {boolean} wantz - if true, compute Schur vectors Z
* @param {NonNegativeInteger} N - order of the matrix H
* @param {integer} ilo - first row/col of the active block (0-based)
* @param {integer} ihi - last row/col of the active block (0-based)
* @param {Complex128Array} H - upper Hessenberg matrix, modified in place
* @param {integer} strideH1 - stride of first dimension of H (complex elements)
* @param {integer} strideH2 - stride of second dimension of H (complex elements)
* @param {NonNegativeInteger} offsetH - starting index for H (complex elements)
* @param {Complex128Array} W - output eigenvalues
* @param {integer} strideW - stride for W (complex elements)
* @param {NonNegativeInteger} offsetW - starting index for W (complex elements)
* @param {integer} iloz - first row of Z to update (0-based)
* @param {integer} ihiz - last row of Z to update (0-based)
* @param {Complex128Array} Z - Schur vectors, modified if wantz is true
* @param {integer} strideZ1 - stride of first dimension of Z (complex elements)
* @param {integer} strideZ2 - stride of second dimension of Z (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
* @returns {integer} info - 0 on success, >0 if failed to converge
*/
function zlahqr( wantt, wantz, N, ilo, ihi, H, strideH1, strideH2, offsetH, W, strideW, offsetW, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ ) {
	let kdefl, rtemp, info, sz1 = NaN, sz2 = NaN, oZ = NaN, tst, aa, ab, ba, bb, h10, h21;
	let jlo, jhi, t1r, t1i, v2r = NaN, v2i = NaN, t2r, sumr = NaN, sumi = NaN, scr, sci, tempr;
	let tempi, absc, tr, ti, ur, ui, xr, xi, yr, yi, sx, s, temp, converged, dr, di;
	let its, h11sr, h11si, hkjr = NaN, hkji = NaN, hk1jr = NaN, hk1ji = NaN, i, i1 = NaN, i2 = NaN, j = NaN, k = NaN, l, m;

	// ilo and ihi and iloz and ihiz are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;
	iloz += 1;
	ihiz += 1;

	info = 0;

	if ( N === 0 ) {
		return 0;
	}

	const Hv = reinterpret( H, 0 );
	const Wv = reinterpret( W, 0 );
	const sh1 = strideH1 * 2;
	const sh2 = strideH2 * 2;
	const oH = offsetH * 2;
	const sw = strideW * 2;
	const oW = offsetW * 2;

	// Z is referenced only when wantz (every read of Zv is under `if ( wantz )`).
	const Zv = ( wantz ) ? reinterpret( Z, 0 ) : new Float64Array( 0 );
	if ( wantz ) {
		sz1 = strideZ1 * 2;
		sz2 = strideZ2 * 2;
		oZ = offsetZ * 2;
	}

	if ( ilo === ihi ) {
		Wv[ oW + ( ilo - 1 ) * sw ] = Hv[ oH + ( ilo - 1 ) * sh1 + ( ilo - 1 ) * sh2 ];
		Wv[ oW + ( ilo - 1 ) * sw + 1 ] = Hv[ oH + ( ilo - 1 ) * sh1 + ( ilo - 1 ) * sh2 + 1 ];
		return 0;
	}

	// Clear sub-sub-diagonal
	for ( j = ilo; j <= ihi - 3; j++ ) {
		Hv[ oH + ( j + 1 ) * sh1 + ( j - 1 ) * sh2 ] = 0.0;
		Hv[ oH + ( j + 1 ) * sh1 + ( j - 1 ) * sh2 + 1 ] = 0.0;
		Hv[ oH + ( j + 2 ) * sh1 + ( j - 1 ) * sh2 ] = 0.0;
		Hv[ oH + ( j + 2 ) * sh1 + ( j - 1 ) * sh2 + 1 ] = 0.0;
	}
	if ( ilo <= ihi - 2 ) {
		Hv[ oH + ( ihi - 1 ) * sh1 + ( ihi - 3 ) * sh2 ] = 0.0;
		Hv[ oH + ( ihi - 1 ) * sh1 + ( ihi - 3 ) * sh2 + 1 ] = 0.0;
	}

	if ( wantt ) {
		jlo = 1;
		jhi = N;
	} else {
		jlo = ilo;
		jhi = ihi;
	}

	// Ensure subdiagonal elements are real
	for ( i = ilo + 1; i <= ihi; i++ ) {
		if ( Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ] !== RZERO ) {
			temp = cabs1( Hv, oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 );
			// SC = H( I, I-1 ) / CABS1( H( I, I-1 ) )
			scr = Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ];
			sci = Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ];
			CDIV[ 0 ] = mixed.rdivRe( scr, sci, temp );
			CDIV[ 1 ] = mixed.rdivIm( scr, sci, temp );
			scr = CDIV[ 0 ];
			sci = CDIV[ 1 ];
			absc = hypot( scr, sci );

			// SC = DCONJG( SC ) / ABS( SC )
			CDIV[ 0 ] = mixed.rdivRe( scr, -sci, absc );
			CDIV[ 1 ] = mixed.rdivIm( scr, -sci, absc );
			scr = CDIV[ 0 ];
			sci = CDIV[ 1 ];

			// Fortran: H( I, I-1 ) = ABS( H( I, I-1 ) ) — modulus, not CABS1
			Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ] = hypot( Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ], Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ] );
			Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ] = 0.0;
			SCALE.re = scr;
			SCALE.im = sci;
			zscal( jhi - i + 1, SCALE, H, strideH2, offsetH + ( i - 1 ) * strideH1 + ( i - 1 ) * strideH2 );
			SCALE.im = -sci; // conj( SC ), also for Z
			zscal( Math.min( jhi, i + 1 ) - jlo + 1, SCALE, H, strideH1, offsetH + ( jlo - 1 ) * strideH1 + ( i - 1 ) * strideH2 );
			if ( wantz ) {
				zscal( ihiz - iloz + 1, SCALE, Z, strideZ1, offsetZ + ( iloz - 1 ) * strideZ1 + ( i - 1 ) * strideZ2 );
			}
		}
	}

	const nh = ihi - ilo + 1;
	const nz = ihiz - iloz + 1;
	const smlnum = SAFMIN * ( nh / ULP );

	if ( wantt ) {
		i1 = 1;
		i2 = N;
	}

	const itmax = 30 * Math.max( 10, nh );
	kdefl = 0;

	const vv = reinterpret( VV, 0 );
	vv.fill( 0.0 );
	const tauV = reinterpret( tauBuf, 0 );
	tauV.fill( 0.0 );
	const scratch = SCRATCH;
	scratch.fill( 0.0 );

	i = ihi;

	while ( i >= ilo ) { // eslint-disable-line no-unmodified-loop-condition
		l = ilo;
		converged = false;

		for ( its = 0; its <= itmax; its++ ) {
			// Look for single small subdiagonal element
			for ( k = i; k >= l + 1; k-- ) {
				if ( cabs1( Hv, oH + ( k - 1 ) * sh1 + ( k - 2 ) * sh2 ) <= smlnum ) {
					break;
				}
				tst = cabs1( Hv, oH + ( k - 2 ) * sh1 + ( k - 2 ) * sh2 ) + cabs1( Hv, oH + ( k - 1 ) * sh1 + ( k - 1 ) * sh2 );
				if ( tst === RZERO ) {
					if ( k - 2 >= ilo ) {
						tst += Math.abs( Hv[ oH + ( k - 2 ) * sh1 + ( k - 3 ) * sh2 ] );
					}
					if ( k + 1 <= ihi ) {
						tst += Math.abs( Hv[ oH + k * sh1 + ( k - 1 ) * sh2 ] );
					}
				}
				if ( Math.abs( Hv[ oH + ( k - 1 ) * sh1 + ( k - 2 ) * sh2 ] ) <= ULP * tst ) {
					ab = maxnum( cabs1( Hv, oH + ( k - 1 ) * sh1 + ( k - 2 ) * sh2 ), cabs1( Hv, oH + ( k - 2 ) * sh1 + ( k - 1 ) * sh2 ) );
					ba = minnum( cabs1( Hv, oH + ( k - 1 ) * sh1 + ( k - 2 ) * sh2 ), cabs1( Hv, oH + ( k - 2 ) * sh1 + ( k - 1 ) * sh2 ) );
					aa = maxnum( cabs1( Hv, oH + ( k - 1 ) * sh1 + ( k - 1 ) * sh2 ), cabs1diff( Hv, oH + ( k - 2 ) * sh1 + ( k - 2 ) * sh2, oH + ( k - 1 ) * sh1 + ( k - 1 ) * sh2 ) );
					bb = minnum( cabs1( Hv, oH + ( k - 1 ) * sh1 + ( k - 1 ) * sh2 ), cabs1diff( Hv, oH + ( k - 2 ) * sh1 + ( k - 2 ) * sh2, oH + ( k - 1 ) * sh1 + ( k - 1 ) * sh2 ) );
					s = aa + ab;
					if ( ba * ( ab / s ) <= maxnum( smlnum, ULP * ( bb * ( aa / s ) ) ) ) {
						break;
					}
				}
			}
			l = k;

			if ( l > ilo ) {
				Hv[ oH + ( l - 1 ) * sh1 + ( l - 2 ) * sh2 ] = 0.0;
				Hv[ oH + ( l - 1 ) * sh1 + ( l - 2 ) * sh2 + 1 ] = 0.0;
			}

			if ( l >= i ) {
				converged = true;
				break;
			}

			kdefl += 1;

			if ( !wantt ) {
				i1 = l;
				i2 = i;
			}

			// Determine shift
			if ( ( kdefl % ( 2 * KEXSH ) ) === 0 ) {
				s = DAT1 * Math.abs( Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ] );
				tr = s + Hv[ oH + ( i - 1 ) * sh1 + ( i - 1 ) * sh2 ];
				ti = 0.0 + Hv[ oH + ( i - 1 ) * sh1 + ( i - 1 ) * sh2 + 1 ]; // T = S + H( I, I ), real + complex: ( s + x, 0 + y )
			} else if ( ( kdefl % KEXSH ) === 0 ) {
				s = DAT1 * Math.abs( Hv[ oH + l * sh1 + ( l - 1 ) * sh2 ] );
				tr = s + Hv[ oH + ( l - 1 ) * sh1 + ( l - 1 ) * sh2 ];
				ti = 0.0 + Hv[ oH + ( l - 1 ) * sh1 + ( l - 1 ) * sh2 + 1 ];
			} else {
				// Wilkinson shift
				tr = Hv[ oH + ( i - 1 ) * sh1 + ( i - 1 ) * sh2 ];
				ti = Hv[ oH + ( i - 1 ) * sh1 + ( i - 1 ) * sh2 + 1 ];
				cmplx.sqrtTo( scratch, 0, Hv[ oH + ( i - 2 ) * sh1 + ( i - 1 ) * sh2 ], Hv[ oH + ( i - 2 ) * sh1 + ( i - 1 ) * sh2 + 1 ] );
				ur = scratch[ 0 ];
				ui = scratch[ 1 ];
				cmplx.sqrtTo( scratch, 0, Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ], Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ] );
				xr = scratch[ 0 ];
				xi = scratch[ 1 ];
				cmul( ur, ui, xr, xi, scratch );
				ur = scratch[ 0 ];
				ui = scratch[ 1 ];

				s = Math.abs( ur ) + Math.abs( ui );
				if ( s !== RZERO ) {
					// X = HALF*( H( I-1, I-1 )-T ), real times complex ( x, y ): ( x*HALF - y*0, x*0 + y*HALF )
					dr = Hv[ oH + ( i - 2 ) * sh1 + ( i - 2 ) * sh2 ] - tr;
					di = Hv[ oH + ( i - 2 ) * sh1 + ( i - 2 ) * sh2 + 1 ] - ti;
					xr = mixed.rmulRe( HALF, dr, di );
					xi = mixed.rmulIm( HALF, dr, di );
					sx = Math.abs( xr ) + Math.abs( xi );
					s = maxnum( s, sx );
					CDIV[ 0 ] = mixed.rdivRe( xr, xi, s );
					CDIV[ 1 ] = mixed.rdivIm( xr, xi, s );
					cmul( CDIV[ 0 ], CDIV[ 1 ], CDIV[ 0 ], CDIV[ 1 ], scratch );
					yr = scratch[ 0 ];
					yi = scratch[ 1 ];
					CDIV[ 0 ] = mixed.rdivRe( ur, ui, s );
					CDIV[ 1 ] = mixed.rdivIm( ur, ui, s );
					cmul( CDIV[ 0 ], CDIV[ 1 ], CDIV[ 0 ], CDIV[ 1 ], scratch );
					yr += scratch[ 0 ];
					yi += scratch[ 1 ];
					cmplx.sqrtTo( scratch, 0, yr, yi );
					// Y = S*SQRT( ... ), real times complex
					yr = mixed.rmulRe( s, scratch[ 0 ], scratch[ 1 ] );
					yi = mixed.rmulIm( s, scratch[ 0 ], scratch[ 1 ] );

					if ( sx > RZERO ) {
						// Fortran: DBLE(X/SX)*DBLE(Y) + DIMAG(X/SX)*DIMAG(Y)
						// This is Re(conj(X/SX)*Y), i.e. a dot product, not Re(X/SX * Y)
						CDIV[ 0 ] = mixed.rdivRe( xr, xi, sx );
						CDIV[ 1 ] = mixed.rdivIm( xr, xi, sx );
						if ( CDIV[ 0 ] * yr + CDIV[ 1 ] * yi < RZERO ) {
							yr = -yr;
							yi = -yi;
						}
					}
					ZLADIV_Xv[ 0 ] = ur;
					ZLADIV_Xv[ 1 ] = ui;
					ZLADIV_Yv[ 0 ] = xr + yr;
					ZLADIV_Yv[ 1 ] = xi + yi;
					zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
					cmul( ur, ui, ZLADIV_OUTv[ 0 ], ZLADIV_OUTv[ 1 ], scratch );
					tr -= scratch[ 0 ];
					ti -= scratch[ 1 ];
				}
			}

			// Look for two consecutive small subdiagonal elements
			for ( m = i - 1; m >= l + 1; m-- ) {
				h11sr = Hv[ oH + ( m - 1 ) * sh1 + ( m - 1 ) * sh2 ] - tr;
				h11si = Hv[ oH + ( m - 1 ) * sh1 + ( m - 1 ) * sh2 + 1 ] - ti;
				h21 = Hv[ oH + m * sh1 + ( m - 1 ) * sh2 ];
				s = cabs1a( h11sr, h11si ) + Math.abs( h21 );
				CDIV[ 0 ] = mixed.rdivRe( h11sr, h11si, s );
				CDIV[ 1 ] = mixed.rdivIm( h11sr, h11si, s );
				h11sr = CDIV[ 0 ];
				h11si = CDIV[ 1 ];
				h21 /= s;
				vv[ 0 ] = h11sr;
				vv[ 1 ] = h11si;
				vv[ 2 ] = h21;
				vv[ 3 ] = 0.0;
				h10 = Hv[ oH + ( m - 1 ) * sh1 + ( m - 2 ) * sh2 ];
				if ( Math.abs( h10 ) * Math.abs( h21 ) <= ULP * ( cabs1a( h11sr, h11si ) * ( cabs1( Hv, oH + ( m - 1 ) * sh1 + ( m - 1 ) * sh2 ) + cabs1( Hv, oH + m * sh1 + m * sh2 ) ) ) ) {
					break;
				}
			}
			if ( m === l ) {
				h11sr = Hv[ oH + ( l - 1 ) * sh1 + ( l - 1 ) * sh2 ] - tr;
				h11si = Hv[ oH + ( l - 1 ) * sh1 + ( l - 1 ) * sh2 + 1 ] - ti;
				h21 = Hv[ oH + l * sh1 + ( l - 1 ) * sh2 ];
				s = cabs1a( h11sr, h11si ) + Math.abs( h21 );
				CDIV[ 0 ] = mixed.rdivRe( h11sr, h11si, s );
				CDIV[ 1 ] = mixed.rdivIm( h11sr, h11si, s );
				h11sr = CDIV[ 0 ];
				h11si = CDIV[ 1 ];
				h21 /= s;
				vv[ 0 ] = h11sr;
				vv[ 1 ] = h11si;
				vv[ 2 ] = h21;
				vv[ 3 ] = 0.0;
			}

			// Single-shift QR step
			for ( k = m; k <= i - 1; k++ ) {
				if ( k > m ) {
					zcopy( 2, H, strideH1, offsetH + ( k - 1 ) * strideH1 + ( k - 2 ) * strideH2, VV, 1, 0 );
				}
				zlarfg( 2, VV, 0, VV, 1, 1, tauBuf, 0 );
				if ( k > m ) {
					Hv[ oH + ( k - 1 ) * sh1 + ( k - 2 ) * sh2 ] = vv[ 0 ];
					Hv[ oH + ( k - 1 ) * sh1 + ( k - 2 ) * sh2 + 1 ] = vv[ 1 ];
					Hv[ oH + k * sh1 + ( k - 2 ) * sh2 ] = 0.0;
					Hv[ oH + k * sh1 + ( k - 2 ) * sh2 + 1 ] = 0.0;
				}
				v2r = vv[ 2 ];
				v2i = vv[ 3 ];
				t1r = tauV[ 0 ];
				t1i = tauV[ 1 ];

				// T2 = DBLE( T1*V2 ) is real, so T2*H is mixed arithmetic (CONVENTIONS C6)
				t2r = t1r * v2r - t1i * v2i;

				// Apply reflector from the left
				for ( j = k; j <= i2; j++ ) {
					hkjr = Hv[ oH + ( k - 1 ) * sh1 + ( j - 1 ) * sh2 ];
					hkji = Hv[ oH + ( k - 1 ) * sh1 + ( j - 1 ) * sh2 + 1 ];
					hk1jr = Hv[ oH + k * sh1 + ( j - 1 ) * sh2 ];
					hk1ji = Hv[ oH + k * sh1 + ( j - 1 ) * sh2 + 1 ];

					// SUM = conjg(T1)*H(K,J) + T2*H(K+1,J)
					sumr = ( t1r * hkjr + t1i * hkji ) + mixed.rmulRe( t2r, hk1jr, hk1ji );
					sumi = ( t1r * hkji - t1i * hkjr ) + mixed.rmulIm( t2r, hk1jr, hk1ji );
					Hv[ oH + ( k - 1 ) * sh1 + ( j - 1 ) * sh2 ] = hkjr - sumr;
					Hv[ oH + ( k - 1 ) * sh1 + ( j - 1 ) * sh2 + 1 ] = hkji - sumi;

					// H(K+1,J) -= SUM*V2
					Hv[ oH + k * sh1 + ( j - 1 ) * sh2 ] = hk1jr - ( sumr * v2r - sumi * v2i );
					Hv[ oH + k * sh1 + ( j - 1 ) * sh2 + 1 ] = hk1ji - ( sumr * v2i + sumi * v2r );
				}

				// Apply reflector from the right
				for ( j = i1; j <= Math.min( k + 2, i ); j++ ) {
					hkjr = Hv[ oH + ( j - 1 ) * sh1 + ( k - 1 ) * sh2 ];
					hkji = Hv[ oH + ( j - 1 ) * sh1 + ( k - 1 ) * sh2 + 1 ];
					hk1jr = Hv[ oH + ( j - 1 ) * sh1 + k * sh2 ];
					hk1ji = Hv[ oH + ( j - 1 ) * sh1 + k * sh2 + 1 ];

					// SUM = T1*H(J,K) + T2*H(J,K+1)
					sumr = ( t1r * hkjr - t1i * hkji ) + mixed.rmulRe( t2r, hk1jr, hk1ji );
					sumi = ( t1r * hkji + t1i * hkjr ) + mixed.rmulIm( t2r, hk1jr, hk1ji );
					Hv[ oH + ( j - 1 ) * sh1 + ( k - 1 ) * sh2 ] = hkjr - sumr;
					Hv[ oH + ( j - 1 ) * sh1 + ( k - 1 ) * sh2 + 1 ] = hkji - sumi;

					// H(J,K+1) -= SUM*conjg(V2)
					Hv[ oH + ( j - 1 ) * sh1 + k * sh2 ] = hk1jr - ( sumr * v2r + sumi * v2i );
					Hv[ oH + ( j - 1 ) * sh1 + k * sh2 + 1 ] = hk1ji - ( sumi * v2r - sumr * v2i );
				}

				if ( wantz ) {
					for ( j = iloz; j <= ihiz; j++ ) {
						hkjr = Zv[ oZ + ( j - 1 ) * sz1 + ( k - 1 ) * sz2 ];
						hkji = Zv[ oZ + ( j - 1 ) * sz1 + ( k - 1 ) * sz2 + 1 ];
						hk1jr = Zv[ oZ + ( j - 1 ) * sz1 + k * sz2 ];
						hk1ji = Zv[ oZ + ( j - 1 ) * sz1 + k * sz2 + 1 ];
						sumr = ( t1r * hkjr - t1i * hkji ) + mixed.rmulRe( t2r, hk1jr, hk1ji );
						sumi = ( t1r * hkji + t1i * hkjr ) + mixed.rmulIm( t2r, hk1jr, hk1ji );
						Zv[ oZ + ( j - 1 ) * sz1 + ( k - 1 ) * sz2 ] = hkjr - sumr;
						Zv[ oZ + ( j - 1 ) * sz1 + ( k - 1 ) * sz2 + 1 ] = hkji - sumi;
						Zv[ oZ + ( j - 1 ) * sz1 + k * sz2 ] = hk1jr - ( sumr * v2r + sumi * v2i );
						Zv[ oZ + ( j - 1 ) * sz1 + k * sz2 + 1 ] = hk1ji - ( sumi * v2r - sumr * v2i );
					}
				}

				if ( k === m && m > l ) {
					tempr = RONE - t1r;
					tempi = 0.0 - t1i; // TEMP = ONE - T1 with ONE = (1, 0): 0 - t1i, +0 for t1i = +0
					absc = hypot( tempr, tempi );
					CDIV[ 0 ] = mixed.rdivRe( tempr, tempi, absc );
					CDIV[ 1 ] = mixed.rdivIm( tempr, tempi, absc );
					tempr = CDIV[ 0 ];
					tempi = CDIV[ 1 ];
					cmul( Hv[ oH + m * sh1 + ( m - 1 ) * sh2 ], Hv[ oH + m * sh1 + ( m - 1 ) * sh2 + 1 ], tempr, -tempi, scratch );
					Hv[ oH + m * sh1 + ( m - 1 ) * sh2 ] = scratch[ 0 ];
					Hv[ oH + m * sh1 + ( m - 1 ) * sh2 + 1 ] = scratch[ 1 ];
					if ( m + 2 <= i ) {
						cmul( Hv[ oH + ( m + 1 ) * sh1 + m * sh2 ], Hv[ oH + ( m + 1 ) * sh1 + m * sh2 + 1 ], tempr, tempi, scratch );
						Hv[ oH + ( m + 1 ) * sh1 + m * sh2 ] = scratch[ 0 ];
						Hv[ oH + ( m + 1 ) * sh1 + m * sh2 + 1 ] = scratch[ 1 ];
					}
					for ( j = m; j <= i; j++ ) {
						if ( j !== m + 1 ) {
							SCALE.re = tempr;
							if ( i2 > j ) {
								SCALE.im = tempi;
								zscal( i2 - j, SCALE, H, strideH2, offsetH + ( j - 1 ) * strideH1 + j * strideH2 );
							}
							SCALE.im = -tempi; // conj( TEMP ), also for Z
							zscal( j - i1, SCALE, H, strideH1, offsetH + ( i1 - 1 ) * strideH1 + ( j - 1 ) * strideH2 );
							if ( wantz ) {
								zscal( nz, SCALE, Z, strideZ1, offsetZ + ( iloz - 1 ) * strideZ1 + ( j - 1 ) * strideZ2 );
							}
						}
					}
				}
			}

			// Ensure H(I,I-1) is real
			tempr = Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ];
			tempi = Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ];
			if ( tempi !== RZERO ) {
				rtemp = hypot( tempr, tempi );
				Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 ] = rtemp;
				Hv[ oH + ( i - 1 ) * sh1 + ( i - 2 ) * sh2 + 1 ] = 0.0;
				CDIV[ 0 ] = mixed.rdivRe( tempr, tempi, rtemp );
				CDIV[ 1 ] = mixed.rdivIm( tempr, tempi, rtemp );
				tempr = CDIV[ 0 ];
				tempi = CDIV[ 1 ];
				SCALE.re = tempr;
				if ( i2 > i ) {
					SCALE.im = -tempi;
					zscal( i2 - i, SCALE, H, strideH2, offsetH + ( i - 1 ) * strideH1 + i * strideH2 );
				}
				SCALE.im = tempi; // TEMP, also for Z
				zscal( i - i1, SCALE, H, strideH1, offsetH + ( i1 - 1 ) * strideH1 + ( i - 1 ) * strideH2 );
				if ( wantz ) {
					zscal( nz, SCALE, Z, strideZ1, offsetZ + ( iloz - 1 ) * strideZ1 + ( i - 1 ) * strideZ2 );
				}
			}
		}

		if ( !converged ) {
			info = i;
			return info;
		}

		// Eigenvalue found
		Wv[ oW + ( i - 1 ) * sw ] = Hv[ oH + ( i - 1 ) * sh1 + ( i - 1 ) * sh2 ];
		Wv[ oW + ( i - 1 ) * sw + 1 ] = Hv[ oH + ( i - 1 ) * sh1 + ( i - 1 ) * sh2 + 1 ];
		kdefl = 0;
		i = l - 1;
	}

	return 0;
}


// EXPORTS //

export default zlahqr;
