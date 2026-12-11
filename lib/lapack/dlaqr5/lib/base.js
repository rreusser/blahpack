/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlaqr1 from '../../dlaqr1/lib/base.js';
import dlarfg from '../../dlarfg/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dgemm from '../../../blas/dgemm/lib/base.js';


// VARIABLES //

const SAFMIN = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ALPHA_ARR = new Float64Array( 1 );
const TAU_ARR = new Float64Array( 1 );
const VT = new Float64Array( 3 );


// MAIN //

/**
* Performs a single small-bulge multi-shift QR sweep on an upper Hessenberg
* matrix, chasing a chain of bulges from left to right. Called by dlaqr0.
*
* @private
* @param {boolean} wantt - whether the quasi-triangular Schur factor is being computed
* @param {boolean} wantz - whether the orthogonal Schur factor is being computed
* @param {integer} kacc22 - computation mode (0, 1, or 2) for far-from-diagonal updates
* @param {NonNegativeInteger} N - order of the Hessenberg matrix H
* @param {integer} ktop - 0-based index of first row/col of active block
* @param {integer} kbot - 0-based index of last row/col of active block
* @param {NonNegativeInteger} nshfts - number of shifts (must be positive and even)
* @param {Float64Array} SR - real parts of shifts, length nshfts
* @param {integer} strideSR - stride for SR
* @param {NonNegativeInteger} offsetSR - offset for SR
* @param {Float64Array} SI - imaginary parts of shifts, length nshfts
* @param {integer} strideSI - stride for SI
* @param {NonNegativeInteger} offsetSI - offset for SI
* @param {Float64Array} H - Hessenberg matrix (N-by-N), modified in-place
* @param {integer} strideH1 - row stride for H
* @param {integer} strideH2 - column stride for H
* @param {NonNegativeInteger} offsetH - offset for H
* @param {integer} iloz - 0-based first row of Z to update
* @param {NonNegativeInteger} ihiz - 0-based last row of Z to update
* @param {Float64Array} Z - orthogonal matrix, updated if wantz
* @param {integer} strideZ1 - row stride for Z
* @param {integer} strideZ2 - column stride for Z
* @param {NonNegativeInteger} offsetZ - offset for Z
* @param {Float64Array} V - scratch matrix for reflectors (3-by-nshfts/2)
* @param {integer} strideV1 - row stride for V
* @param {integer} strideV2 - column stride for V
* @param {NonNegativeInteger} offsetV - offset for V
* @param {Float64Array} U - scratch matrix for accumulated reflections
* @param {integer} strideU1 - row stride for U
* @param {integer} strideU2 - column stride for U
* @param {NonNegativeInteger} offsetU - offset for U
* @param {integer} nv - number of rows available in WV
* @param {Float64Array} WV - workspace matrix
* @param {integer} strideWV1 - row stride for WV
* @param {integer} strideWV2 - column stride for WV
* @param {NonNegativeInteger} offsetWV - offset for WV
* @param {NonNegativeInteger} nh - number of columns available in WH
* @param {Float64Array} WH - workspace matrix
* @param {integer} strideWH1 - row stride for WH
* @param {integer} strideWH2 - column stride for WH
* @param {NonNegativeInteger} offsetWH - offset for WH
* @returns {Float64Array} `WH`
*/
function dlaqr5( wantt, wantz, kacc22, N, ktop, kbot, nshfts, SR, strideSR, offsetSR, SI, strideSI, offsetSI, H, strideH1, strideH2, offsetH, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, V, strideV1, strideV2, offsetV, U, strideU1, strideU2, offsetU, nv, WV, strideWV1, strideWV2, offsetWV, nh, WH, strideWH1, strideWH2, offsetWH ) { // eslint-disable-line max-len
	const alphaArr = ALPHA_ARR;
	let refsum;
	const tauArr = TAU_ARR;
	let ndcol, krcol, bmp22, incol, swap, beta, jtop, jbot, jcol, jlen, jrow;
	let mbot, mtop, tst1, tst2;
	// The reference's 1-based names, as the index arithmetic below uses them
	// ktop, kbot, iloz and ihiz are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	const KTOP = ktop + 1;
	const KBOT = kbot + 1;
	const ILOZ = iloz + 1;
	const IHIZ = ihiz + 1;
	const sWV1 = strideWV1;
	const sWV2 = strideWV2;
	const sWH1 = strideWH1;
	const sWH2 = strideWH2;
	let h11, h12, h21, h22, scl, kms, m22;
	const sH1 = strideH1;
	const sH2 = strideH2;
	const sZ1 = strideZ1;
	const sZ2 = strideZ2;
	const sV1 = strideV1;
	const sV2 = strideV2;
	const sU1 = strideU1;
	const sU2 = strideU2;
	const oWV = offsetWV;
	const oWH = offsetWH;
	const vt = VT;
	vt.fill( 0.0 );
	let nu, k1, i2, i4, t1, t2, t3;
	const oH = offsetH;
	const bH = oH - sH1 - sH2; // 1-based ( i, j ): bH + ( i * sH1 ) + ( j * sH2 )
	const oZ = offsetZ;
	const bZ = oZ - sZ1 - sZ2; // 1-based ( i, j ): bZ + ( i * sZ1 ) + ( j * sZ2 )
	const oV = offsetV;
	const bV = oV - sV1 - sV2; // 1-based ( i, j ): bV + ( i * sV1 ) + ( j * sV2 )
	const oU = offsetU;
	const bU = oU - sU1 - sU2; // 1-based ( i, j ): bU + ( i * sU1 ) + ( j * sU2 )
	let k, m, j, i;

	// ==== If there are no shifts, then there is nothing to do. ====
	if ( nshfts < 2 ) {
		return WH;
	}

	// ==== If the active block is empty or 1-by-1, then nothing to do. ====
	if ( KTOP >= KBOT ) {
		return WH;
	}

	// ==== Shuffle shifts into pairs of real shifts and pairs of complex
	//      Conjugate shifts, assuming complex conjugate shifts are already
	//      Adjacent to one another. ====
	for ( i = 1; i <= nshfts - 2; i += 2 ) {
		if ( SI[ offsetSI + ( i - 1 ) * strideSI ] !== -SI[ offsetSI + i * strideSI ] ) {
			swap = SR[ offsetSR + ( i - 1 ) * strideSR ];
			SR[ offsetSR + ( i - 1 ) * strideSR ] = SR[ offsetSR + i * strideSR ];
			SR[ offsetSR + i * strideSR ] = SR[ offsetSR + ( i + 1 ) * strideSR ];
			SR[ offsetSR + ( i + 1 ) * strideSR ] = swap;

			swap = SI[ offsetSI + ( i - 1 ) * strideSI ];
			SI[ offsetSI + ( i - 1 ) * strideSI ] = SI[ offsetSI + i * strideSI ];
			SI[ offsetSI + i * strideSI ] = SI[ offsetSI + ( i + 1 ) * strideSI ];
			SI[ offsetSI + ( i + 1 ) * strideSI ] = swap;
		}
	}

	// ==== NSHFTS is supposed to be even, but if odd, reduce by one. ====
	const ns = nshfts - ( nshfts % 2 );

	// ==== Machine constants for deflation ====
	const safmin = SAFMIN;
	const smlnum = safmin * ( N / ULP );

	// ==== Use accumulated reflections to update far-from-diagonal entries? ====
	const accum = ( kacc22 === 1 ) || ( kacc22 === 2 );

	// ==== Clear trash ====
	if ( KTOP + 2 <= KBOT ) {
		H[ bH + ( ( KTOP + 2 ) * sH1 ) + ( KTOP * sH2 ) ] = 0.0;
	}

	// ==== NBMPS = number of 2-shift bulges in the chain ====
	const nbmps = ( ns / 2 ) | 0;

	// ==== KDU = width of slab ====
	const kdu = 4 * nbmps;

	// 1-based idx: SR[ oSR + ( idx * strideSR ) ]
	const oSR = offsetSR - strideSR;
	// 1-based idx: SI[ oSI + ( idx * strideSI ) ]
	const oSI = offsetSI - strideSI;

	// ==== Create and chase chains of NBMPS bulges ====
	// Fortran: DO 180 INCOL = KTOP - 2*NBMPS + 1, KBOT - 2, 2*NBMPS
	for ( incol = KTOP - 2 * nbmps + 1; incol <= KBOT - 2; incol += 2 * nbmps ) {
		// JTOP = Index from which updates from the right start.
		if ( accum ) {
			jtop = Math.max( KTOP, incol );
		} else if ( wantt ) {
			jtop = 1;
		} else {
			jtop = KTOP;
		}

		ndcol = incol + kdu;
		if ( accum ) {
			dlaset( 'all', kdu, kdu, 0.0, 1.0, U, sU1, sU2, oU );
		}

		// ==== Near-the-diagonal bulge chase. ====
		// Fortran: DO 145 KRCOL = INCOL, MIN( INCOL+2*NBMPS-1, KBOT-2 )
		for ( krcol = incol; krcol <= Math.min( incol + 2 * nbmps - 1, KBOT - 2 ); krcol++ ) {
			mtop = Math.max( 1, ( ( KTOP - krcol ) / 2 + 1 ) | 0 );
			mbot = Math.min( nbmps, ( ( KBOT - krcol - 1 ) / 2 ) | 0 );
			m22 = mbot + 1;
			bmp22 = ( mbot < nbmps ) && ( krcol + 2 * ( m22 - 1 ) ) === ( KBOT - 2 );

			// ==== Special case: 2-by-2 reflection at bottom ====
			if ( bmp22 ) {
				k = krcol + 2 * ( m22 - 1 );

				if ( k === KTOP - 1 ) {
					// Generate initial reflector from shifts
					dlaqr1( 2, H, sH1, sH2, bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ), SR[ oSR + ( ( 2 * m22 - 1 ) * strideSR ) ], SI[ oSI + ( ( 2 * m22 - 1 ) * strideSI ) ], SR[ oSR + ( ( 2 * m22 ) * strideSR ) ], SI[ oSI + ( ( 2 * m22 ) * strideSI ) ], V, sV1, bV + sV1 + ( m22 * sV2 ) );

					alphaArr[ 0 ] = V[ bV + sV1 + ( m22 * sV2 ) ];
					dlarfg( 2, alphaArr, 0, V, sV1, bV + ( 2 * sV1 ) + ( m22 * sV2 ), tauArr, 0 );
					V[ bV + sV1 + ( m22 * sV2 ) ] = tauArr[ 0 ];
				} else {
					alphaArr[ 0 ] = H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ];
					V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ] = H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ];
					dlarfg( 2, alphaArr, 0, V, sV1, bV + ( 2 * sV1 ) + ( m22 * sV2 ), tauArr, 0 );
					V[ bV + sV1 + ( m22 * sV2 ) ] = tauArr[ 0 ];
					H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] = alphaArr[ 0 ];
					H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
				}

				// ==== Perform update from right within computational window. ====
				t1 = V[ bV + sV1 + ( m22 * sV2 ) ];
				t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ];
				for ( j = jtop; j <= Math.min( KBOT, k + 3 ); j++ ) {
					refsum = H[ bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 ) ] + V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ] * H[ bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 ) ];
					H[ bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 ) ] = H[ bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 ) ] - refsum * t1;
					H[ bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 ) ] = H[ bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 ) ] - refsum * t2;
				}

				// ==== Perform update from left within computational window. ====
				if ( accum ) {
					jbot = Math.min( ndcol, KBOT );
				} else if ( wantt ) {
					jbot = N;
				} else {
					jbot = KBOT;
				}
				t1 = V[ bV + sV1 + ( m22 * sV2 ) ];
				t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ];
				for ( j = k + 1; j <= jbot; j++ ) {
					refsum = H[ bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 ) ] + V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ] * H[ bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 ) ];
					H[ bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 ) ] = H[ bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 ) ] - refsum * t1;
					H[ bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 ) ] = H[ bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 ) ] - refsum * t2;
				}

				// ==== Convergence test ====
				if ( k >= KTOP ) {
					if ( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] !== 0.0 ) {
						tst1 = Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] ) + Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
						if ( tst1 === 0.0 ) {
							if ( k >= KTOP + 1 ) {
								tst1 += Math.abs( H[ bH + ( k * sH1 ) + ( ( k - 1 ) * sH2 ) ] );
							}
							if ( k >= KTOP + 2 ) {
								tst1 += Math.abs( H[ bH + ( k * sH1 ) + ( ( k - 2 ) * sH2 ) ] );
							}
							if ( k >= KTOP + 3 ) {
								tst1 += Math.abs( H[ bH + ( k * sH1 ) + ( ( k - 3 ) * sH2 ) ] );
							}
							if ( k <= KBOT - 2 ) {
								tst1 += Math.abs( H[ bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
							}
							if ( k <= KBOT - 3 ) {
								tst1 += Math.abs( H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
							}
							if ( k <= KBOT - 4 ) {
								tst1 += Math.abs( H[ bH + ( ( k + 4 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
							}
						}
						if ( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] ) <= maxnum( smlnum, ULP * tst1 ) ) {
							h12 = maxnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
							h21 = minnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
							h11 = maxnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] - H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
							h22 = minnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] - H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
							scl = h11 + h12;
							tst2 = h22 * ( h11 / scl );

							if ( tst2 === 0.0 || h21 * ( h12 / scl ) <= maxnum( smlnum, ULP * tst2 ) ) {
								H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
							}
						}
					}
				}

				// ==== Accumulate orthogonal transformations. ====
				if ( accum ) {
					kms = k - incol;
					t1 = V[ bV + sV1 + ( m22 * sV2 ) ];
					t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ];
					for ( j = Math.max( 1, KTOP - incol ); j <= kdu; j++ ) {
						refsum = U[ bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 ) ] + V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ] * U[ bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 ) ];
						U[ bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 ) ] = U[ bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 ) ] - refsum * t1;
						U[ bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 ) ] = U[ bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 ) ] - refsum * t2;
					}
				} else if ( wantz ) {
					t1 = V[ bV + sV1 + ( m22 * sV2 ) ];
					t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ];
					for ( j = ILOZ; j <= IHIZ; j++ ) {
						refsum = Z[ bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 ) ] + V[ bV + ( 2 * sV1 ) + ( m22 * sV2 ) ] * Z[ bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 ) ];
						Z[ bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 ) ] = Z[ bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 ) ] - refsum * t1;
						Z[ bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 ) ] = Z[ bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 ) ] - refsum * t2;
					}
				}
			} // end bmp22

			// ==== Normal case: Chain of 3-by-3 reflections ====
			// Fortran: DO 80 M = MBOT, MTOP, -1
			for ( m = mbot; m >= mtop; m-- ) {
				k = krcol + 2 * ( m - 1 );

				if ( k === KTOP - 1 ) {
					// Generate initial reflector from shifts
					dlaqr1( 3, H, sH1, sH2, bH + ( KTOP * sH1 ) + ( KTOP * sH2 ), SR[ oSR + ( ( 2 * m - 1 ) * strideSR ) ], SI[ oSI + ( ( 2 * m - 1 ) * strideSI ) ], SR[ oSR + ( ( 2 * m ) * strideSR ) ], SI[ oSI + ( ( 2 * m ) * strideSI ) ], V, sV1, bV + sV1 + ( m * sV2 ) );

					alphaArr[ 0 ] = V[ bV + sV1 + ( m * sV2 ) ];
					dlarfg( 3, alphaArr, 0, V, sV1, bV + ( 2 * sV1 ) + ( m * sV2 ), tauArr, 0 );
					V[ bV + sV1 + ( m * sV2 ) ] = tauArr[ 0 ];
				} else {
					// ==== Perform delayed transformation of row below Mth bulge.
					//      Exploit fact that first two elements of row are actually zero. ====
					t1 = V[ bV + sV1 + ( m * sV2 ) ];
					t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ];
					t3 = t1 * V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ];
					refsum = V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 ) ];
					H[ bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 ) ] = -refsum * t1;
					H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] = -refsum * t2;
					H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 ) ] = H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 ) ] - refsum * t3;

					// ==== Calculate reflection to move Mth bulge one step. ====
					alphaArr[ 0 ] = H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ];
					V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] = H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ];
					V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] = H[ bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 ) ];
					dlarfg( 3, alphaArr, 0, V, sV1, bV + ( 2 * sV1 ) + ( m * sV2 ), tauArr, 0 );
					beta = alphaArr[ 0 ];
					V[ bV + sV1 + ( m * sV2 ) ] = tauArr[ 0 ];

					// ==== A Bulge may collapse because of vigilant deflation

					//      Or destructive underflow. ====
					if ( H[ bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 ) ] !== 0.0 || H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] !== 0.0 || H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 ) ] === 0.0 ) {
						// ==== Typical case: not collapsed (yet). ====
						H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] = beta;
						H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
						H[ bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
					} else {
						// ==== Atypical case: collapsed. Attempt to reintroduce
						//      Ignoring H(K+1,K) and H(K+2,K). ====
						dlaqr1( 3, H, sH1, sH2, bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ), SR[ oSR + ( ( 2 * m - 1 ) * strideSR ) ], SI[ oSI + ( ( 2 * m - 1 ) * strideSI ) ], SR[ oSR + ( ( 2 * m ) * strideSR ) ], SI[ oSI + ( ( 2 * m ) * strideSI ) ], vt, 1, 0 );

						alphaArr[ 0 ] = vt[ 0 ];
						dlarfg( 3, alphaArr, 0, vt, 1, 1, tauArr, 0 );
						vt[ 0 ] = tauArr[ 0 ];

						t1 = vt[ 0 ];
						t2 = t1 * vt[ 1 ];
						t3 = t1 * vt[ 2 ];
						refsum = H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] + vt[ 1 ] * H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ];

						if ( Math.abs( H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ] - refsum * t2 ) + Math.abs( refsum * t3 ) > ULP * ( Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] ) + Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) + Math.abs( H[ bH + ( ( k + 2 ) * sH1 ) + ( ( k + 2 ) * sH2 ) ] ) ) ) {
							// ==== Starting a new bulge here would create non-negligible fill.
							//      Use the old one with trepidation. ====
							H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] = beta;
							H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
							H[ bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
						} else {
							// ==== Starting a new bulge here would create only negligible fill.
							//      Replace the old reflector with the new one. ====
							H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] = H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] - refsum * t1;
							H[ bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
							H[ bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
							V[ bV + sV1 + ( m * sV2 ) ] = vt[ 0 ];
							V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] = vt[ 1 ];
							V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] = vt[ 2 ];
						}
					}
				}

				// ==== Apply reflection from the right and the first column of
				//      Update from the left. ====
				t1 = V[ bV + sV1 + ( m * sV2 ) ];
				t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ];
				t3 = t1 * V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ];
				for ( j = jtop; j <= Math.min( KBOT, k + 3 ); j++ ) {
					refsum = H[ bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 ) ] + V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 ) ] + V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( j * sH1 ) + ( ( k + 3 ) * sH2 ) ];
					H[ bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 ) ] = H[ bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 ) ] - refsum * t1;
					H[ bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 ) ] = H[ bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 ) ] - refsum * t2;
					H[ bH + ( j * sH1 ) + ( ( k + 3 ) * sH2 ) ] = H[ bH + ( j * sH1 ) + ( ( k + 3 ) * sH2 ) ] - refsum * t3;
				}

				// ==== Perform update from left for subsequent column. ====
				refsum = H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] + V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] + V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ];
				H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] = H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] - refsum * t1;
				H[ bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] = H[ bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] - refsum * t2;
				H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] = H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] - refsum * t3;

				// ==== Convergence test ====
				if ( k < KTOP ) {
					continue;
				}
				if ( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] !== 0.0 ) {
					tst1 = Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] ) + Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
					if ( tst1 === 0.0 ) {
						if ( k >= KTOP + 1 ) {
							tst1 += Math.abs( H[ bH + ( k * sH1 ) + ( ( k - 1 ) * sH2 ) ] );
						}
						if ( k >= KTOP + 2 ) {
							tst1 += Math.abs( H[ bH + ( k * sH1 ) + ( ( k - 2 ) * sH2 ) ] );
						}
						if ( k >= KTOP + 3 ) {
							tst1 += Math.abs( H[ bH + ( k * sH1 ) + ( ( k - 3 ) * sH2 ) ] );
						}
						if ( k <= KBOT - 2 ) {
							tst1 += Math.abs( H[ bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
						}
						if ( k <= KBOT - 3 ) {
							tst1 += Math.abs( H[ bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
						}
						if ( k <= KBOT - 4 ) {
							tst1 += Math.abs( H[ bH + ( ( k + 4 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] );
						}
					}
					if ( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] ) <= maxnum( smlnum, ULP * tst1 ) ) {
						h12 = maxnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
						h21 = minnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
						h11 = maxnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] - H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
						h22 = minnum( Math.abs( H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ), Math.abs( H[ bH + ( k * sH1 ) + ( k * sH2 ) ] - H[ bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 ) ] ) );
						scl = h11 + h12;
						tst2 = h22 * ( h11 / scl );

						if ( tst2 === 0.0 || h21 * ( h12 / scl ) <= maxnum( smlnum, ULP * tst2 ) ) {
							H[ bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 ) ] = 0.0;
						}
					}
				}
			} // end DO 80

			// ==== Multiply H by reflections from the left ====
			if ( accum ) {
				jbot = Math.min( ndcol, KBOT );
			} else if ( wantt ) {
				jbot = N;
			} else {
				jbot = KBOT;
			}

			// Fortran: DO 100 M = MBOT, MTOP, -1
			for ( m = mbot; m >= mtop; m-- ) {
				k = krcol + 2 * ( m - 1 );
				t1 = V[ bV + sV1 + ( m * sV2 ) ];
				t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ];
				t3 = t1 * V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ];
				for ( j = Math.max( KTOP, krcol + 2 * m ); j <= jbot; j++ ) {
					refsum = H[ bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 ) ] + V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 ) ] + V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] * H[ bH + ( ( k + 3 ) * sH1 ) + ( j * sH2 ) ];
					H[ bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 ) ] = H[ bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 ) ] - refsum * t1;
					H[ bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 ) ] = H[ bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 ) ] - refsum * t2;
					H[ bH + ( ( k + 3 ) * sH1 ) + ( j * sH2 ) ] = H[ bH + ( ( k + 3 ) * sH1 ) + ( j * sH2 ) ] - refsum * t3;
				}
			}

			// ==== Accumulate orthogonal transformations. ====
			if ( accum ) {
				// ==== Accumulate U. ====
				for ( m = mbot; m >= mtop; m-- ) {
					k = krcol + 2 * ( m - 1 );
					kms = k - incol;
					i2 = Math.max( 1, KTOP - incol );
					i2 = Math.max( i2, kms - ( krcol - incol ) + 1 );
					i4 = Math.min( kdu, krcol + 2 * ( mbot - 1 ) - incol + 5 );
					t1 = V[ bV + sV1 + ( m * sV2 ) ];
					t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ];
					t3 = t1 * V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ];
					for ( j = i2; j <= i4; j++ ) {
						refsum = U[ bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 ) ] + V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] * U[ bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 ) ] + V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] * U[ bU + ( j * sU1 ) + ( ( kms + 3 ) * sU2 ) ];
						U[ bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 ) ] = U[ bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 ) ] - refsum * t1;
						U[ bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 ) ] = U[ bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 ) ] - refsum * t2;
						U[ bU + ( j * sU1 ) + ( ( kms + 3 ) * sU2 ) ] = U[ bU + ( j * sU1 ) + ( ( kms + 3 ) * sU2 ) ] - refsum * t3;
					}
				}
			} else if ( wantz ) {
				// ==== U is not accumulated, so update Z now. ====
				for ( m = mbot; m >= mtop; m-- ) {
					k = krcol + 2 * ( m - 1 );
					t1 = V[ bV + sV1 + ( m * sV2 ) ];
					t2 = t1 * V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ];
					t3 = t1 * V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ];
					for ( j = ILOZ; j <= IHIZ; j++ ) {
						refsum = Z[ bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 ) ] + V[ bV + ( 2 * sV1 ) + ( m * sV2 ) ] * Z[ bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 ) ] + V[ bV + ( 3 * sV1 ) + ( m * sV2 ) ] * Z[ bZ + ( j * sZ1 ) + ( ( k + 3 ) * sZ2 ) ];
						Z[ bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 ) ] = Z[ bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 ) ] - refsum * t1;
						Z[ bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 ) ] = Z[ bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 ) ] - refsum * t2;
						Z[ bZ + ( j * sZ1 ) + ( ( k + 3 ) * sZ2 ) ] = Z[ bZ + ( j * sZ1 ) + ( ( k + 3 ) * sZ2 ) ] - refsum * t3;
					}
				}
			}
		} // end DO 145 (krcol)

		// ==== Use U (if accumulated) to update far-from-diagonal entries in H.
		//      If required, use U to update Z as well. ====
		if ( accum ) {
			if ( wantt ) {
				jtop = 1;
				jbot = N;
			} else {
				jtop = KTOP;
				jbot = KBOT;
			}
			k1 = Math.max( 1, KTOP - incol );
			nu = ( kdu - Math.max( 0, ndcol - KBOT ) ) - k1 + 1;

			// ==== Horizontal Multiply ====

			// Fortran: DO 150 JCOL = MIN( NDCOL, KBOT ) + 1, JBOT, NH
			for ( jcol = Math.min( ndcol, KBOT ) + 1; jcol <= jbot; jcol += nh ) {
				jlen = Math.min( nh, jbot - jcol + 1 );

				// dgemm( 'C', 'N', nu, jlen, nu, 1.0, U(k1,k1), ..., H(incol+k1,jcol), ..., 0.0, WH, ... )
				dgemm( 'transpose', 'no-transpose', nu, jlen, nu, 1.0, U, sU1, sU2, bU + ( k1 * sU1 ) + ( k1 * sU2 ), H, sH1, sH2, bH + ( ( incol + k1 ) * sH1 ) + ( jcol * sH2 ), 0.0, WH, sWH1, sWH2, oWH );

				// dlacpy( 'all', nu, jlen, WH, ..., H(incol+k1, jcol), ... )
				dlacpy( 'all', nu, jlen, WH, sWH1, sWH2, oWH, H, sH1, sH2, bH + ( ( incol + k1 ) * sH1 ) + ( jcol * sH2 ) );
			}

			// ==== Vertical multiply ====
			// Fortran: DO 160 JROW = JTOP, MAX( KTOP, INCOL ) - 1, NV
			for ( jrow = jtop; jrow <= Math.max( KTOP, incol ) - 1; jrow += nv ) {
				jlen = Math.min( nv, Math.max( KTOP, incol ) - jrow );
				dgemm( 'no-transpose', 'no-transpose', jlen, nu, nu, 1.0, H, sH1, sH2, bH + ( jrow * sH1 ) + ( ( incol + k1 ) * sH2 ), U, sU1, sU2, bU + ( k1 * sU1 ) + ( k1 * sU2 ), 0.0, WV, sWV1, sWV2, oWV );
				dlacpy( 'all', jlen, nu, WV, sWV1, sWV2, oWV, H, sH1, sH2, bH + ( jrow * sH1 ) + ( ( incol + k1 ) * sH2 ) );
			}

			// ==== Z multiply (also vertical) ====
			if ( wantz ) {
				for ( jrow = ILOZ; jrow <= IHIZ; jrow += nv ) {
					jlen = Math.min( nv, IHIZ - jrow + 1 );
					dgemm( 'no-transpose', 'no-transpose', jlen, nu, nu, 1.0, Z, sZ1, sZ2, bZ + ( jrow * sZ1 ) + ( ( incol + k1 ) * sZ2 ), U, sU1, sU2, bU + ( k1 * sU1 ) + ( k1 * sU2 ), 0.0, WV, sWV1, sWV2, oWV );
					dlacpy( 'all', jlen, nu, WV, sWV1, sWV2, oWV, Z, sZ1, sZ2, bZ + ( jrow * sZ1 ) + ( ( incol + k1 ) * sZ2 ) );
				}
			}
		}
	} // end DO 180 (incol)
	return WH;
}


// EXPORTS //

export default dlaqr5;
