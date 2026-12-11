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

import { maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlanv2 from '../../dlanv2/lib/base.js';
import dlarfg from '../../dlarfg/lib/base.js';
import drot from '../../../blas/drot/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const DAT1 = 3.0 / 4.0;
const DAT2 = -0.4375;
const KEXSH = 10;

const SAFMIN = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const A_DLAHQR = new Float64Array( 1 );
const B_DLAHQR = new Float64Array( 1 );
const C_DLAHQR = new Float64Array( 1 );
const D_DLAHQR = new Float64Array( 1 );
const RT1R_OUT = new Float64Array( 1 );
const RT1I_OUT = new Float64Array( 1 );
const RT2R_OUT = new Float64Array( 1 );
const RT2I_OUT = new Float64Array( 1 );
const CS_OUT = new Float64Array( 1 );
const SN_OUT = new Float64Array( 1 );
const V_DLAHQR = new Float64Array( 3 );
const TAU = new Float64Array( 1 );


// MAIN //

/**
* Computes the eigenvalues and optionally the Schur factorization of an upper.
* Hessenberg matrix, using the double-shift implicit QR algorithm.
*
* On exit, H is upper quasi-triangular (Schur form) if WANTT is true,
* otherwise it is in an unspecified form. The eigenvalues are stored in
* (WR, WI): real parts in WR, imaginary parts in WI. Complex eigenvalues
* come in conjugate pairs stored in consecutive entries.
*
* INFO = 0: success.
* INFO > 0: dlahqr failed to compute all eigenvalues. Element INFO
*           (1-based) of WR and WI contains those eigenvalues which
*           have been successfully computed.
*
* Note: ILO and IHI are 1-based indices (Fortran convention).
*
* @private
* @param {boolean} wantt - if true, compute the full Schur form T
* @param {boolean} wantz - if true, compute the Schur vectors Z
* @param {NonNegativeInteger} N - order of the matrix H
* @param {integer} ilo - first row/col of the block (0-based)
* @param {integer} ihi - last row/col of the block (0-based)
* @param {Float64Array} H - upper Hessenberg matrix
* @param {integer} strideH1 - stride of the first dimension of `H`
* @param {integer} strideH2 - stride of the second dimension of `H`
* @param {NonNegativeInteger} offsetH - starting index for `H`
* @param {Float64Array} WR - output array for real parts of eigenvalues
* @param {integer} strideWR - stride length for `WR`
* @param {NonNegativeInteger} offsetWR - starting index for `WR`
* @param {Float64Array} WI - output array for imaginary parts of eigenvalues
* @param {integer} strideWI - stride length for `WI`
* @param {NonNegativeInteger} offsetWI - starting index for `WI`
* @param {integer} iloz - first row of Z to update (0-based)
* @param {integer} ihiz - last row of Z to update (0-based)
* @param {Float64Array} Z - Schur vectors (updated if wantz is true)
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @returns {integer} info - 0 on success, >0 if failed to converge
*/
function dlahqr( wantt, wantz, N, ilo, ihi, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ ) {
	const a = A_DLAHQR;
	const b = B_DLAHQR;
	const c = C_DLAHQR;
	const d = D_DLAHQR;
	const rt1rOut = RT1R_OUT;
	const rt1iOut = RT1I_OUT;
	const rt2rOut = RT2R_OUT;
	const rt2iOut = RT2I_OUT;
	const csOut = CS_OUT;
	const snOut = SN_OUT;
	let rtdisc, kdefl, info, h21s, rt1r, rt1i, rt2r, rt2i, h11, h12, h21;
	let h22, sum, tst, det, its, aa, ab, ba, bb, cs, sn, nr, tr, t1, t2, t3, v2;
	let v3, i1 = NaN, i2 = NaN, s, i, j = NaN, k, l, m;

	// ilo and ihi and iloz and ihiz are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;
	iloz += 1;
	ihiz += 1;

	// Working arrays: v[3] for reflectors, tau[1] for dlarfg output
	const v = V_DLAHQR;
	v.fill( 0.0 );
	const tau = TAU;

	info = 0;

	// Quick return if possible
	if ( N === 0 ) {
		return info;
	}

	// The algorithm keeps the Fortran 1-based indices i, l, m, k (and ilo, ihi)
	// and converts to 0-based only at array access points.

	if ( ilo === ihi ) {
		WR[ offsetWR + ( ilo - 1 ) * strideWR ] = H[ offsetH + ( ilo - 1 ) * strideH1 + ( ilo - 1 ) * strideH2 ];
		WI[ offsetWI + ( ilo - 1 ) * strideWI ] = ZERO;
		return info;
	}

	// Clear sub-sub-diagonal entries (ensure upper Hessenberg form)
	for ( j = ilo; j <= ihi - 3; j++ ) {
		H[ offsetH + ( j + 1 ) * strideH1 + ( j - 1 ) * strideH2 ] = ZERO;
		H[ offsetH + ( j + 1 + 1 ) * strideH1 + ( j - 1 ) * strideH2 ] = ZERO;
	}
	if ( ilo <= ihi - 2 ) {
		H[ offsetH + ( ihi - 1 ) * strideH1 + ( ihi - 2 - 1 ) * strideH2 ] = ZERO;
	}

	const nh = ihi - ilo + 1;
	const nz = ihiz - iloz + 1;

	// Small-number threshold
	const smlnum = SAFMIN * ( nh / ULP );

	// Set range for applying transformations
	if ( wantt ) {
		i1 = 1;
		i2 = N;
	}

	// Maximum iterations
	const itmax = 30 * Math.max( 10, nh );

	// Deflation counter
	kdefl = 0;

	// Main loop: i is the deflation pointer (1-based), starts at ihi, works down
	i = ihi;

	// Outer deflation loop (Fortran label 20)
	while ( i >= ilo ) {
		l = ilo;

		// Inner iteration loop (Fortran DO 140 ITS = 0, ITMAX)
		let converged = false; // eslint-disable-line no-var
		for ( its = 0; its <= itmax; its++ ) {
			// Look for single small sub-diagonal element (Fortran DO 30, label 40)
			for ( k = i; k >= l + 1; k-- ) {
				if ( Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] ) <= smlnum ) {
					break;
				}
				tst = Math.abs( H[ offsetH + ( k - 1 - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] ) + Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] );
				if ( tst === ZERO ) {
					if ( k - 2 >= ilo ) {
						tst += Math.abs( H[ offsetH + ( k - 1 - 1 ) * strideH1 + ( k - 2 - 1 ) * strideH2 ] );
					}
					if ( k + 1 <= ihi ) {
						tst += Math.abs( H[ offsetH + ( k + 1 - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] );
					}
				}
				if ( Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] ) <= ULP * tst ) {
					ab = maxnum( Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] ), Math.abs( H[ offsetH + ( k - 1 - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] ) );
					ba = minnum( Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] ), Math.abs( H[ offsetH + ( k - 1 - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] ) );
					aa = maxnum( Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] ), Math.abs( H[ offsetH + ( k - 1 - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] - H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] ) );
					bb = minnum( Math.abs( H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] ), Math.abs( H[ offsetH + ( k - 1 - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] - H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] ) );
					s = aa + ab;
					if ( ba * ( ab / s ) <= maxnum( smlnum, ULP * ( bb * ( aa / s ) ) ) ) {
						break;
					}
				}
			}
			// After the search loop, k is the row where the subdiagonal is negligible
			l = k;

			if ( l > ilo ) {
				// Set the small subdiagonal element to zero
				H[ offsetH + ( l - 1 ) * strideH1 + ( l - 1 - 1 ) * strideH2 ] = ZERO;
			}

			// Check if we've deflated a 1x1 or 2x2 block (Fortran: IF(L.GE.I-1) GO TO 150)
			if ( l >= i - 1 ) {
				converged = true;
				break;
			}

			kdefl += 1;

			// Set range for transformations when not computing full Schur form
			if ( !wantt ) {
				i1 = l;
				i2 = i;
			}

			// Determine shift
			if ( ( kdefl % ( 2 * KEXSH ) ) === 0 ) {
				// Exceptional shift (type 1)
				s = Math.abs( H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ] ) + Math.abs( H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 2 - 1 ) * strideH2 ] );
				h11 = DAT1 * s + H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 ) * strideH2 ];
				h12 = DAT2 * s;
				h21 = s;
				h22 = h11;
			} else if ( ( kdefl % KEXSH ) === 0 ) {
				// Exceptional shift (type 2)
				s = Math.abs( H[ offsetH + ( l + 1 - 1 ) * strideH1 + ( l - 1 ) * strideH2 ] ) + Math.abs( H[ offsetH + ( l + 2 - 1 ) * strideH1 + ( l + 1 - 1 ) * strideH2 ] );
				h11 = DAT1 * s + H[ offsetH + ( l - 1 ) * strideH1 + ( l - 1 ) * strideH2 ];
				h12 = DAT2 * s;
				h21 = s;
				h22 = h11;
			} else {
				// Wilkinson shift: eigenvalues of the 2x2 block at bottom
				h11 = H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ];
				h21 = H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ];
				h12 = H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 1 ) * strideH2 ];
				h22 = H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 ) * strideH2 ];
			}

			s = Math.abs( h11 ) + Math.abs( h12 ) + Math.abs( h21 ) + Math.abs( h22 );
			if ( s === ZERO ) {
				rt1r = ZERO;
				rt1i = ZERO;
				rt2r = ZERO;
				rt2i = ZERO;
			} else {
				h11 /= s;
				h21 /= s;
				h12 /= s;
				h22 /= s;
				tr = ( h11 + h22 ) / TWO;
				det = ( h11 - tr ) * ( h22 - tr ) - h12 * h21;
				rtdisc = Math.sqrt( Math.abs( det ) );
				if ( det >= ZERO ) {
					// Complex conjugate shifts
					rt1r = tr * s;
					rt2r = rt1r;
					rt1i = rtdisc * s;
					rt2i = -rt1i;
				} else {
					// Real shifts
					rt1r = tr + rtdisc;
					rt2r = tr - rtdisc;
					if ( Math.abs( rt1r - h22 ) <= Math.abs( rt2r - h22 ) ) {
						rt1r *= s;
						rt2r = rt1r;
					} else {
						rt2r *= s;
						rt1r = rt2r;
					}
					rt1i = ZERO;
					rt2i = ZERO;
				}
			}

			// Look for two consecutive small subdiagonal elements (Fortran DO 50, label 60)
			for ( m = i - 2; m >= l; m-- ) {
				h21s = H[ offsetH + ( m + 1 - 1 ) * strideH1 + ( m - 1 ) * strideH2 ];
				s = Math.abs( H[ offsetH + ( m - 1 ) * strideH1 + ( m - 1 ) * strideH2 ] - rt2r ) + Math.abs( rt2i ) + Math.abs( h21s );
				h21s = H[ offsetH + ( m + 1 - 1 ) * strideH1 + ( m - 1 ) * strideH2 ] / s;
				v[ 0 ] = h21s * H[ offsetH + ( m - 1 ) * strideH1 + ( m + 1 - 1 ) * strideH2 ] + ( H[ offsetH + ( m - 1 ) * strideH1 + ( m - 1 ) * strideH2 ] - rt1r ) * ( ( H[ offsetH + ( m - 1 ) * strideH1 + ( m - 1 ) * strideH2 ] - rt2r ) / s ) - rt1i * ( rt2i / s );
				v[ 1 ] = h21s * ( H[ offsetH + ( m - 1 ) * strideH1 + ( m - 1 ) * strideH2 ] + H[ offsetH + ( m + 1 - 1 ) * strideH1 + ( m + 1 - 1 ) * strideH2 ] - rt1r - rt2r );
				v[ 2 ] = h21s * H[ offsetH + ( m + 2 - 1 ) * strideH1 + ( m + 1 - 1 ) * strideH2 ];
				s = Math.abs( v[ 0 ] ) + Math.abs( v[ 1 ] ) + Math.abs( v[ 2 ] );
				v[ 0 ] /= s;
				v[ 1 ] /= s;
				v[ 2 ] /= s;
				if ( m === l ) {
					break;
				}
				if ( Math.abs( H[ offsetH + ( m - 1 ) * strideH1 + ( m - 1 - 1 ) * strideH2 ] ) * ( Math.abs( v[ 1 ] ) + Math.abs( v[ 2 ] ) ) <= ULP * Math.abs( v[ 0 ] ) * ( Math.abs( H[ offsetH + ( m - 1 - 1 ) * strideH1 + ( m - 1 - 1 ) * strideH2 ] ) + Math.abs( H[ offsetH + ( m - 1 ) * strideH1 + ( m - 1 ) * strideH2 ] ) + Math.abs( H[ offsetH + ( m + 1 - 1 ) * strideH1 + ( m + 1 - 1 ) * strideH2 ] ) ) ) {
					break;
				}
			}

			// Double shift QR step (Fortran DO 130)
			for ( k = m; k <= i - 1; k++ ) {
				// NR is the order of the reflector (2 or 3)
				nr = Math.min( 3, i - k + 1 );
				if ( k > m ) {
					dcopy( nr, H, strideH1, offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2, v, 1, 0 );
				}
				dlarfg( nr, v, 0, v, 1, 1, tau, 0 );
				t1 = tau[ 0 ];
				if ( k > m ) {
					H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] = v[ 0 ];
					H[ offsetH + ( k + 1 - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] = ZERO;
					if ( k < i - 1 ) {
						H[ offsetH + ( k + 2 - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] = ZERO;
					}
				} else if ( m > l ) {
					// Use Householder to introduce bulge
					H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] = H[ offsetH + ( k - 1 ) * strideH1 + ( k - 1 - 1 ) * strideH2 ] * ( ONE - t1 );
				}
				v2 = v[ 1 ];
				t2 = t1 * v2;
				if ( nr === 3 ) {
					v3 = v[ 2 ];
					t3 = t1 * v3;

					// Apply reflector from the left to rows K..I2, columns K..I2
					for ( j = k; j <= i2; j++ ) {
						sum = H[ offsetH + ( k - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] + v2 * H[ offsetH + ( k + 1 - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] + v3 * H[ offsetH + ( k + 2 - 1 ) * strideH1 + ( j - 1 ) * strideH2 ];
						H[ offsetH + ( k - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] -= sum * t1;
						H[ offsetH + ( k + 1 - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] -= sum * t2;
						H[ offsetH + ( k + 2 - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] -= sum * t3;
					}

					// Apply reflector from the right to rows I1..min(K+3,I), columns K..K+2
					for ( j = i1; j <= Math.min( k + 3, i ); j++ ) {
						sum = H[ offsetH + ( j - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] + v2 * H[ offsetH + ( j - 1 ) * strideH1 + ( k + 1 - 1 ) * strideH2 ] + v3 * H[ offsetH + ( j - 1 ) * strideH1 + ( k + 2 - 1 ) * strideH2 ];
						H[ offsetH + ( j - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] -= sum * t1;
						H[ offsetH + ( j - 1 ) * strideH1 + ( k + 1 - 1 ) * strideH2 ] -= sum * t2;
						H[ offsetH + ( j - 1 ) * strideH1 + ( k + 2 - 1 ) * strideH2 ] -= sum * t3;
					}

					// Accumulate transformations in Z
					if ( wantz ) {
						for ( j = iloz; j <= ihiz; j++ ) {
							sum = Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k - 1 ) * strideZ2 ] + v2 * Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k + 1 - 1 ) * strideZ2 ] + v3 * Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k + 2 - 1 ) * strideZ2 ];
							Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k - 1 ) * strideZ2 ] -= sum * t1;
							Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k + 1 - 1 ) * strideZ2 ] -= sum * t2;
							Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k + 2 - 1 ) * strideZ2 ] -= sum * t3;
						}
					}
				} else if ( nr === 2 ) {
					// Apply 2x2 reflector from the left
					for ( j = k; j <= i2; j++ ) {
						sum = H[ offsetH + ( k - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] + v2 * H[ offsetH + ( k + 1 - 1 ) * strideH1 + ( j - 1 ) * strideH2 ];
						H[ offsetH + ( k - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] -= sum * t1;
						H[ offsetH + ( k + 1 - 1 ) * strideH1 + ( j - 1 ) * strideH2 ] -= sum * t2;
					}

					// Apply 2x2 reflector from the right
					for ( j = i1; j <= i; j++ ) {
						sum = H[ offsetH + ( j - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] + v2 * H[ offsetH + ( j - 1 ) * strideH1 + ( k + 1 - 1 ) * strideH2 ];
						H[ offsetH + ( j - 1 ) * strideH1 + ( k - 1 ) * strideH2 ] -= sum * t1;
						H[ offsetH + ( j - 1 ) * strideH1 + ( k + 1 - 1 ) * strideH2 ] -= sum * t2;
					}

					// Accumulate transformations in Z
					if ( wantz ) {
						for ( j = iloz; j <= ihiz; j++ ) {
							sum = Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k - 1 ) * strideZ2 ] + v2 * Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k + 1 - 1 ) * strideZ2 ];
							Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k - 1 ) * strideZ2 ] -= sum * t1;
							Z[ offsetZ + ( j - 1 ) * strideZ1 + ( k + 1 - 1 ) * strideZ2 ] -= sum * t2;
						}
					}
				}
			}
		}

		if ( !converged ) {
			// Failed to converge in ITMAX iterations
			info = i;
			return info;
		}

		// Deflation (Fortran label 150)
		if ( l === i ) {
			// 1x1 deflation: eigenvalue found
			WR[ offsetWR + ( i - 1 ) * strideWR ] = H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 ) * strideH2 ];
			WI[ offsetWI + ( i - 1 ) * strideWI ] = ZERO;
		} else if ( l === i - 1 ) {
			// 2x2 deflation: use dlanv2 to compute eigenvalues and optionally Schur form
			a[ 0 ] = H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ];
			b[ 0 ] = H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 1 ) * strideH2 ];
			c[ 0 ] = H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ];
			d[ 0 ] = H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 ) * strideH2 ];
			dlanv2( a, b, c, d, rt1rOut, rt1iOut, rt2rOut, rt2iOut, csOut, snOut );
			H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ] = a[ 0 ];
			H[ offsetH + ( i - 1 - 1 ) * strideH1 + ( i - 1 ) * strideH2 ] = b[ 0 ];
			H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2 ] = c[ 0 ];
			H[ offsetH + ( i - 1 ) * strideH1 + ( i - 1 ) * strideH2 ] = d[ 0 ];
			WR[ offsetWR + ( i - 1 - 1 ) * strideWR ] = rt1rOut[ 0 ];
			WI[ offsetWI + ( i - 1 - 1 ) * strideWI ] = rt1iOut[ 0 ];
			WR[ offsetWR + ( i - 1 ) * strideWR ] = rt2rOut[ 0 ];
			WI[ offsetWI + ( i - 1 ) * strideWI ] = rt2iOut[ 0 ];
			cs = csOut[ 0 ];
			sn = snOut[ 0 ];

			if ( wantt ) {
				// Apply rotation to the rest of H
				if ( i2 > i ) {
					drot( i2 - i, H, strideH2, offsetH + ( i - 1 - 1 ) * strideH1 + ( i + 1 - 1 ) * strideH2, H, strideH2, offsetH + ( i - 1 ) * strideH1 + ( i + 1 - 1 ) * strideH2, cs, sn );
				}
				drot( i - i1 - 1, H, strideH1, offsetH + ( i1 - 1 ) * strideH1 + ( i - 1 - 1 ) * strideH2, H, strideH1, offsetH + ( i1 - 1 ) * strideH1 + ( i - 1 ) * strideH2, cs, sn );
			}
			if ( wantz ) {
				// Apply rotation to Z
				drot( nz, Z, strideZ1, offsetZ + ( iloz - 1 ) * strideZ1 + ( i - 1 - 1 ) * strideZ2, Z, strideZ1, offsetZ + ( iloz - 1 ) * strideZ1 + ( i - 1 ) * strideZ2, cs, sn );
			}
		}

		// Reset deflation counter
		kdefl = 0;

		// Move to next block
		i = l - 1;
	}

	return info;
}


// EXPORTS //

export default dlahqr;
