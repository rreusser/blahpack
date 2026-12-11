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

import dlahqr from '../../dlahqr/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlanv2 from '../../dlanv2/lib/base.js';
import dlaqr3, { computeOptimalWorkSize as dlaqr3WorkOpt } from '../../dlaqr3/lib/base.js';
import dlaqr4 from '../../dlaqr4/lib/base.js';
import dlaqr5 from '../../dlaqr5/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const NTINY = 15;
const KEXNW = 5;
const KEXSH = 6;
const WILK1 = 0.75;
const WILK2 = -0.4375;


// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const NS_OUT = new Int32Array( 1 );
const ND = new Int32Array( 1 );
const A_DLAQR0 = new Float64Array( 1 );
const B_DLAQR0 = new Float64Array( 1 );
const C_OUT = new Float64Array( 1 );
const D_DLAQR0 = new Float64Array( 1 );
const RT1R = new Float64Array( 1 );
const RT1I = new Float64Array( 1 );
const RT2R = new Float64Array( 1 );
const RT2I = new Float64Array( 1 );
const CS = new Float64Array( 1 );
const SN = new Float64Array( 1 );
const ZDUM = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT) for DLAQR0.
*
* `LWKOPT = max( 3*NSR/2, LWK )`, where LWK is DLAQR3's optimum for the window `NWR+1` on the active block (the reference's workspace query); 1 for `N <= NTINY`.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} ilo - first row/column of the active block (1-based)
* @param {integer} ihi - last row/column of the active block (1-based)
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( N, ilo, ihi ) {
	let nwr;
	let nsr;
	if ( N <= NTINY ) {
		return 1;
	}
	// The reference's workspace query (LWORK = -1); ISPEC 13 and 15 do not read OPTS, so the query's JBCMPZ is immaterial:
	nwr = ilaenv( 13, 'DLAQR0', 'SV', N, ilo, ihi, -1 );
	nwr = Math.max( 2, nwr );
	nwr = Math.min( ihi - ilo + 1, Math.floor( ( N - 1 ) / 3 ), nwr );
	nsr = ilaenv( 15, 'DLAQR0', 'SV', N, ilo, ihi, -1 );
	nsr = Math.min( nsr, Math.floor( ( N - 3 ) / 6 ), ihi - ilo );
	nsr = Math.max( 2, nsr - ( nsr % 2 ) );
	return Math.max( Math.floor( 3 * nsr / 2 ), dlaqr3WorkOpt( nwr + 1, ilo, ihi ) );
}


// MAIN //

/**
* Computes the eigenvalues of a Hessenberg matrix H and, optionally, the
* matrices T and Z from the Schur decomposition H = Z T Zᵀ, where T is
* an upper quasi-triangular matrix (the Schur form), and Z is the orthogonal
* matrix of Schur vectors.
*
* This is the top-level driver that uses the multishift QR algorithm with
* aggressive early deflation (calls dlaqr3/dlaqr5). For small matrices
* (N <= NTINY = 15), it falls back to dlahqr.
*
* Note: ILO, IHI, ILOZ, IHIZ are 1-based (Fortran convention).
*
* @private
* @param {boolean} wantt - if true, compute full Schur form
* @param {boolean} wantz - if true, compute Schur vectors
* @param {NonNegativeInteger} N - order of the matrix H
* @param {integer} ilo - first row/col of the active block (0-based)
* @param {NonNegativeInteger} ihi - last row/col of the active block (0-based)
* @param {Float64Array} H - upper Hessenberg matrix
* @param {integer} strideH1 - stride of first dim of H
* @param {integer} strideH2 - stride of second dim of H
* @param {NonNegativeInteger} offsetH - starting index for H
* @param {Float64Array} WR - real parts of eigenvalues (output)
* @param {integer} strideWR - stride for WR
* @param {NonNegativeInteger} offsetWR - starting index for WR
* @param {Float64Array} WI - imaginary parts of eigenvalues (output)
* @param {integer} strideWI - stride for WI
* @param {NonNegativeInteger} offsetWI - starting index for WI
* @param {integer} iloz - first row of Z to update (0-based)
* @param {integer} ihiz - last row of Z to update (0-based)
* @param {Float64Array} Z - orthogonal matrix
* @param {integer} strideZ1 - stride of first dim of Z
* @param {integer} strideZ2 - stride of second dim of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Float64Array} WORK - workspace; length at least `1` (the reference's effective minimum: it documents `max(1,N)` but neither checks nor needs it, as it caps the deflation window at `LWORK/2` and the shift count at `2*LWORK/3`; with only a few elements it may not converge and returns `info > 0`, as the reference does); the reference's optimum (`max( 3*NSR/2, LWKOPT of DLAQR3 for the window NWR+1 )`) gives the deflation window and its callees their full room
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} info (0=success, >0=convergence failure at that index)
*/
function dlaqr0( wantt, wantz, N, ilo, ihi, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork ) {
	const nsOut = NS_OUT;
	const nd = ND;
	const a = A_DLAQR0;
	const b = B_DLAQR0;
	const cOut = C_OUT;
	const d = D_DLAQR0;
	const rt1r = RT1R;
	const rt1i = RT1I;
	const rt2r = RT2R;
	const rt2i = RT2I;
	const cs = CS;
	const sn = SN;
	let jbcmpz, nwupbd, nsmax, nwmax, sorted, itmax, kwtop, kbot, ktop, ndfl, ndec = NaN;
	let info, swap, nmin, nwr, nsr, nw, nh, nho, nve, ns, ks, ld, ls, kv, kt;
	let kwv, kwh, ku, kdu, aa, bb, cc, dd, ss, it, k, i, nibble, kacc22;
	let inf, zdum;

	// ilo and ihi and iloz and ihiz are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;
	iloz += 1;
	ihiz += 1;

	// 1-based r, c: oH + ( r * strideH1 ) + ( c * strideH2 )
	const oH = offsetH - strideH1 - strideH2;

	info = 0;

	// Caller-owned workspace: the available length is derived from the
	// provided WORK array (replaces the former scalar `lwork` argument).
	const lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );

	// Quick return for N=0
	if ( N === 0 ) {
		WORK[ offsetWork ] = ONE;
		return 0;
	}

	if ( N <= NTINY ) {
		// Tiny matrices must use DLAHQR
		info = dlahqr( wantt, wantz, N, ilo - 1, ihi - 1, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, iloz - 1, ihiz - 1, Z, strideZ1, strideZ2, offsetZ );
	} else {
		// Use small bulge multi-shift QR with aggressive early deflation
		info = 0;

		// JBCMPZ: 'S' or 'E' for WANTT, then 'V' or 'N' for WANTZ:
		if ( wantt ) {
			jbcmpz = ( wantz ) ? 'SV' : 'SN';
		} else {
			jbcmpz = ( wantz ) ? 'EV' : 'EN';
		}

		// NWR = recommended deflation window size:
		nwr = ilaenv( 13, 'DLAQR0', jbcmpz, N, ilo, ihi, lwork );
		nwr = Math.max( 2, nwr );
		nwr = Math.min( ihi - ilo + 1, Math.floor( ( N - 1 ) / 3 ), nwr );

		// NSR = recommended number of simultaneous shifts:
		nsr = ilaenv( 15, 'DLAQR0', jbcmpz, N, ilo, ihi, lwork );
		nsr = Math.min( nsr, Math.floor( ( N - 3 ) / 6 ), ihi - ilo );
		nsr = Math.max( 2, nsr - ( nsr % 2 ) );

		// DLAHQR/DLAQR0 crossover point:
		nmin = ilaenv( 12, 'DLAQR0', jbcmpz, N, ilo, ihi, lwork );
		nmin = Math.max( NTINY, nmin );

		// Nibble crossover point:
		nibble = ilaenv( 14, 'DLAQR0', jbcmpz, N, ilo, ihi, lwork );
		nibble = Math.max( 0, nibble );

		// Accumulate reflections during the sweep? Use block 2-by-2 structure during the matrix-matrix multiplies?
		kacc22 = ilaenv( 16, 'DLAQR0', jbcmpz, N, ilo, ihi, lwork );
		kacc22 = Math.max( 0, kacc22 );
		kacc22 = Math.min( 2, kacc22 );

		// NWMAX = largest possible deflation window
		nwmax = Math.min( Math.floor( ( N - 1 ) / 3 ), Math.floor( lwork / 2 ) );
		nw = nwmax;

		// NSMAX = largest number of simultaneous shifts
		nsmax = Math.min( Math.floor( ( N - 3 ) / 6 ), Math.floor( 2 * lwork / 3 ) );
		nsmax -= ( nsmax % 2 );

		// NDFL: iteration count restarted at deflation
		ndfl = 1;

		// Iteration limit
		itmax = Math.max( 30, 2 * KEXSH ) * Math.max( 10, ihi - ilo + 1 );

		// Last row and column in the active block
		kbot = ihi;

		// Main loop
		for ( it = 1; it <= itmax; it++ ) {
			// Done when KBOT falls below ILO
			if ( kbot < ilo ) {
				info = 0;
				break;
			}

			// Locate active block
			for ( k = kbot; k >= ilo + 1; k-- ) {
				if ( H[ oH + ( k * strideH1 ) + ( ( k - 1 ) * strideH2 ) ] === ZERO ) {
					break;
				}
			}
			if ( k > ilo && H[ oH + ( k * strideH1 ) + ( ( k - 1 ) * strideH2 ) ] !== ZERO ) {
				k = ilo;
			}
			ktop = k;

			// Select deflation window size
			nh = kbot - ktop + 1;
			nwupbd = Math.min( nh, nwmax );
			if ( ndfl < KEXNW ) {
				nw = Math.min( nwupbd, nwr );
			} else {
				nw = Math.min( nwupbd, 2 * nw );
			}
			if ( nw < nwmax ) {
				if ( nw >= nh - 1 ) {
					nw = nh;
				} else {
					kwtop = kbot - nw + 1;
					if ( Math.abs( H[ oH + ( kwtop * strideH1 ) + ( ( kwtop - 1 ) * strideH2 ) ] ) > Math.abs( H[ oH + ( ( kwtop - 1 ) * strideH1 ) + ( ( kwtop - 2 ) * strideH2 ) ] ) ) {
						nw += 1;
					}
				}
			}
			if ( ndfl < KEXNW ) {
				ndec = -1;
			} else if ( ndec >= 0 || nw >= nwupbd ) {
				ndec += 1;
				if ( nw - ndec < 2 ) {
					ndec = 0;
				}
				nw -= ndec;
			}

			// Workspace partitioning for AED
			kv = N - nw + 1;
			kt = nw + 1;
			nho = ( N - nw - 1 ) - kt + 1;
			kwv = nw + 2;
			nve = ( N - nw ) - kwv + 1;

			// Aggressive early deflation (DLAQR3)
			dlaqr3( wantt, wantz, N, ktop - 1, kbot - 1, nw, H, strideH1, strideH2, offsetH, iloz - 1, ihiz - 1, Z, strideZ1, strideZ2, offsetZ, nsOut, nd, WR, strideWR, offsetWR, WI, strideWI, offsetWI, H, strideH1, strideH2, oH + ( kv * strideH1 ) + strideH2, nho, H, strideH1, strideH2, oH + ( kv * strideH1 ) + ( kt * strideH2 ), nve, H, strideH1, strideH2, oH + ( kwv * strideH1 ) + strideH2, WORK, strideWork, offsetWork );
			ls = nsOut[ 0 ];
			ld = nd[ 0 ];

			// Adjust KBOT
			kbot -= ld;

			// KS points to the shifts
			ks = kbot - ls + 1;

			// Skip QR sweep if enough eigenvalues deflated
			if ( ld === 0 || ( 100 * ld <= nw * nibble && kbot - ktop + 1 > Math.min( nmin, nwmax ) ) ) {
				// NS = nominal number of simultaneous shifts
				ns = Math.min( nsmax, nsr, Math.max( 2, kbot - ktop ) );
				ns -= ( ns % 2 );

				// Exceptional shifts or use shifts from deflation
				if ( ndfl % KEXSH === 0 ) {
					ks = kbot - ns + 1;
					for ( i = kbot; i >= Math.max( ks + 1, ktop + 2 ); i -= 2 ) {
						ss = Math.abs( H[ oH + ( i * strideH1 ) + ( ( i - 1 ) * strideH2 ) ] ) + Math.abs( H[ oH + ( ( i - 1 ) * strideH1 ) + ( ( i - 2 ) * strideH2 ) ] );
						aa = WILK1 * ss + H[ oH + ( i * strideH1 ) + ( i * strideH2 ) ];
						bb = ss;
						cc = WILK2 * ss;
						dd = aa;
						a[ 0 ] = aa;
						b[ 0 ] = bb;
						cOut[ 0 ] = cc;
						d[ 0 ] = dd;
						dlanv2( a, b, cOut, d, rt1r, rt1i, rt2r, rt2i, cs, sn );
						WR[ offsetWR + ( i - 2 ) * strideWR ] = rt1r[ 0 ];
						WI[ offsetWI + ( i - 2 ) * strideWI ] = rt1i[ 0 ];
						WR[ offsetWR + ( i - 1 ) * strideWR ] = rt2r[ 0 ];
						WI[ offsetWI + ( i - 1 ) * strideWI ] = rt2i[ 0 ];
					}
					if ( ks === ktop ) {
						WR[ offsetWR + ks * strideWR ] = H[ oH + ( ( ks + 1 ) * strideH1 ) + ( ( ks + 1 ) * strideH2 ) ];
						WI[ offsetWI + ks * strideWI ] = ZERO;
						WR[ offsetWR + ( ks - 1 ) * strideWR ] = WR[ offsetWR + ks * strideWR ];
						WI[ offsetWI + ( ks - 1 ) * strideWI ] = WI[ offsetWI + ks * strideWI ];
					}
				} else {
					// Get more shifts from trailing submatrix
					if ( kbot - ks + 1 <= Math.floor( ns / 2 ) ) {
						ks = kbot - ns + 1;
						kt = N - ns + 1;
						dlacpy( 'all', ns, ns, H, strideH1, strideH2, oH + ( ks * strideH1 ) + ( ks * strideH2 ), H, strideH1, strideH2, oH + ( kt * strideH1 ) + strideH2 );
						if ( ns > nmin ) {
							inf = dlaqr4( false, false, ns, 0, ns - 1, H, strideH1, strideH2, oH + ( kt * strideH1 ) + strideH2, WR, strideWR, offsetWR + ( ks - 1 ) * strideWR, WI, strideWI, offsetWI + ( ks - 1 ) * strideWI, 0, 0, WORK, 1, 1, offsetWork, WORK, strideWork, offsetWork );
						} else {
							zdum = ZDUM;
							zdum[ 0 ] = 0.0;
							inf = dlahqr( false, false, ns, 0, ns - 1, H, strideH1, strideH2, oH + ( kt * strideH1 ) + strideH2, WR, strideWR, offsetWR + ( ks - 1 ) * strideWR, WI, strideWI, offsetWI + ( ks - 1 ) * strideWI, 0, 0, zdum, 1, 1, 0 );
						}
						ks += inf;

						if ( ks >= kbot ) {
							aa = H[ oH + ( ( kbot - 1 ) * strideH1 ) + ( ( kbot - 1 ) * strideH2 ) ];
							cc = H[ oH + ( kbot * strideH1 ) + ( ( kbot - 1 ) * strideH2 ) ];
							bb = H[ oH + ( ( kbot - 1 ) * strideH1 ) + ( kbot * strideH2 ) ];
							dd = H[ oH + ( kbot * strideH1 ) + ( kbot * strideH2 ) ];
							a[ 0 ] = aa;
							b[ 0 ] = bb;
							cOut[ 0 ] = cc;
							d[ 0 ] = dd;
							dlanv2( a, b, cOut, d, rt1r, rt1i, rt2r, rt2i, cs, sn );
							WR[ offsetWR + ( kbot - 2 ) * strideWR ] = rt1r[ 0 ];
							WI[ offsetWI + ( kbot - 2 ) * strideWI ] = rt1i[ 0 ];
							WR[ offsetWR + ( kbot - 1 ) * strideWR ] = rt2r[ 0 ];
							WI[ offsetWI + ( kbot - 1 ) * strideWI ] = rt2i[ 0 ];
							ks = kbot - 1;
						}
					}

					if ( kbot - ks + 1 > ns ) {
						// Sort shifts (bubble sort keeps conjugate pairs together)
						sorted = false;
						for ( k = kbot; k >= ks + 1; k-- ) {
							if ( sorted ) {
								break;
							}
							sorted = true;
							for ( i = ks; i <= k - 1; i++ ) {
								if ( Math.abs( WR[ offsetWR + ( i - 1 ) * strideWR ] ) + Math.abs( WI[ offsetWI + ( i - 1 ) * strideWI ] ) <
									Math.abs( WR[ offsetWR + i * strideWR ] ) + Math.abs( WI[ offsetWI + i * strideWI ] ) ) {
									sorted = false;
									swap = WR[ offsetWR + ( i - 1 ) * strideWR ];
									WR[ offsetWR + ( i - 1 ) * strideWR ] = WR[ offsetWR + i * strideWR ];
									WR[ offsetWR + i * strideWR ] = swap;
									swap = WI[ offsetWI + ( i - 1 ) * strideWI ];
									WI[ offsetWI + ( i - 1 ) * strideWI ] = WI[ offsetWI + i * strideWI ];
									WI[ offsetWI + i * strideWI ] = swap;
								}
							}
						}
					}

					// Shuffle shifts into pairs
					for ( i = kbot; i >= ks + 2; i -= 2 ) {
						if ( WI[ offsetWI + ( i - 1 ) * strideWI ] !== -WI[ offsetWI + ( i - 2 ) * strideWI ] ) {
							swap = WR[ offsetWR + ( i - 1 ) * strideWR ];
							WR[ offsetWR + ( i - 1 ) * strideWR ] = WR[ offsetWR + ( i - 2 ) * strideWR ];
							WR[ offsetWR + ( i - 2 ) * strideWR ] = WR[ offsetWR + ( i - 3 ) * strideWR ];
							WR[ offsetWR + ( i - 3 ) * strideWR ] = swap;
							swap = WI[ offsetWI + ( i - 1 ) * strideWI ];
							WI[ offsetWI + ( i - 1 ) * strideWI ] = WI[ offsetWI + ( i - 2 ) * strideWI ];
							WI[ offsetWI + ( i - 2 ) * strideWI ] = WI[ offsetWI + ( i - 3 ) * strideWI ];
							WI[ offsetWI + ( i - 3 ) * strideWI ] = swap;
						}
					}
				}

				// If there are only two shifts and both are real, use only one
				if ( kbot - ks + 1 === 2 ) {
					if ( WI[ offsetWI + ( kbot - 1 ) * strideWI ] === ZERO ) {
						if ( Math.abs( WR[ offsetWR + ( kbot - 1 ) * strideWR ] - H[ oH + ( kbot * strideH1 ) + ( kbot * strideH2 ) ] ) <
							Math.abs( WR[ offsetWR + ( kbot - 2 ) * strideWR ] - H[ oH + ( kbot * strideH1 ) + ( kbot * strideH2 ) ] ) ) {
							WR[ offsetWR + ( kbot - 2 ) * strideWR ] = WR[ offsetWR + ( kbot - 1 ) * strideWR ];
						} else {
							WR[ offsetWR + ( kbot - 1 ) * strideWR ] = WR[ offsetWR + ( kbot - 2 ) * strideWR ];
						}
					}
				}

				// Use up to NS shifts
				ns = Math.min( ns, kbot - ks + 1 );
				ns -= ( ns % 2 );
				ks = kbot - ns + 1;

				// Workspace partitioning for QR sweep
				kdu = 2 * ns;
				ku = N - kdu + 1;
				kwh = kdu + 1;
				nho = ( N - kdu + 1 - 4 ) - ( kdu + 1 ) + 1;
				kwv = kdu + 4;
				nve = N - kdu - kwv + 1;

				// Small-bulge multi-shift QR sweep

				// V = WORK used as 2D with LDV=3 (column-major: strideV1=1, strideV2=3)

				// NOTE: dlaqr5 uses 0-based ktop, kbot, iloz, ihiz
				dlaqr5( wantt, wantz, kacc22, N, ktop - 1, kbot - 1, ns, WR, strideWR, offsetWR + ( ks - 1 ) * strideWR, WI, strideWI, offsetWI + ( ks - 1 ) * strideWI, H, strideH1, strideH2, offsetH, iloz - 1, ihiz - 1, Z, strideZ1, strideZ2, offsetZ, WORK, 1, 3, offsetWork, H, strideH1, strideH2, oH + ( ku * strideH1 ) + strideH2, nve, H, strideH1, strideH2, oH + ( kwv * strideH1 ) + strideH2, nho, H, strideH1, strideH2, oH + ( ku * strideH1 ) + ( kwh * strideH2 ) );
			}

			// Note progress
			if ( ld > 0 ) {
				ndfl = 1;
			} else {
				ndfl += 1;
			}
		}

		// If we get here without breaking, iteration limit exceeded
		if ( it > itmax ) {
			info = kbot;
		}
	}

	return info;
}


// EXPORTS //

export default dlaqr0;
export { computeOptimalWorkSize };
