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

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlaqr1 from '../../zlaqr1/lib/base.js';
import zlarfg from '../../zlarfg/lib/base.js';
import zlaset from '../../zlaset/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };
const SCALAR2 = { 're': 0.0, 'im': 0.0 };

const CZERO = new Complex128( 0.0, 0.0 );
const CONE = new Complex128( 1.0, 0.0 );
const SAFMIN = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

const VTca = new Complex128Array( 3 ); // scratch, zeroed where it was allocated
const betaCA = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const tauCA = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const alphaCA = new Complex128Array( 1 ); // scratch, zeroed where it was allocated


// FUNCTIONS //

/**
* CABS1(z) = |Re(z)| + |Im(z)| at a Float64 index.
*
* @private
* @param {Float64Array} v - Float64 view of a complex array
* @param {number} idx - index of the real part in `v`
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Performs a complex multi-shift QR sweep on an upper Hessenberg matrix.
*
* All indices (ktop, kbot, iloz, ihiz) are 1-based (Fortran convention).
*
* @private

* @param {boolean} wantt - wANTT = `true` if the triangular Schur factor is being computed.
* @param {boolean} wantz - wANTZ = `true` if the unitary Schur factor is being computed.
* @param {integer} kacc22 - specifies the computation mode of far-from-diagonal orthogonal updates. = 0: ZLAQR5 does not accumulate reflections and does not use matrix-matrix multiply to update far-from-diagonal matrix entries. = 1: ZLAQR5 accumulates reflections and uses matrix-matrix multiply to update the far-from-diagonal matrix entries. = 2: Same as KACC22 = 1.
* @param {NonNegativeInteger} N - number of columns
* @param {integer} ktop - these are the first and last rows and columns of an isolated diagonal block upon which the QR sweep is to be applied (0-based).
* @param {integer} kbot - these are the first and last rows and columns of an isolated diagonal block upon which the QR sweep is to be applied (0-based).
* @param {NonNegativeInteger} nshfts - nSHFTS gives the number of simultaneous shifts.
* @param {Complex128Array} s - input array
* @param {integer} strideS - stride length for `s`
* @param {NonNegativeInteger} offsetS - starting index for `s`
* @param {Complex128Array} H - input matrix
* @param {integer} strideH1 - stride of the first dimension of `H`
* @param {integer} strideH2 - stride of the second dimension of `H`
* @param {NonNegativeInteger} offsetH - starting index for `H`
* @param {integer} iloz - specify the rows of Z to which transformations must be applied if WANTZ is `true`. 0 <= iloz <= ihiz < N (0-based).
* @param {NonNegativeInteger} ihiz - specify the rows of Z to which transformations must be applied if WANTZ is `true`. 0 <= iloz <= ihiz < N (0-based).
* @param {Complex128Array} Z - input matrix
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Complex128Array} V - input matrix
* @param {integer} strideV1 - stride of the first dimension of `V`
* @param {integer} strideV2 - stride of the second dimension of `V`
* @param {NonNegativeInteger} offsetV - starting index for `V`
* @param {Complex128Array} U - input matrix
* @param {integer} strideU1 - stride of the first dimension of `U`
* @param {integer} strideU2 - stride of the second dimension of `U`
* @param {NonNegativeInteger} offsetU - starting index for `U`
* @param {integer} nv - nV is the number of rows in WV agailable for workspace.
* @param {Complex128Array} WV - input matrix
* @param {integer} strideWV1 - stride of the first dimension of `WV`
* @param {integer} strideWV2 - stride of the second dimension of `WV`
* @param {NonNegativeInteger} offsetWV - starting index for `WV`
* @param {NonNegativeInteger} nh - nH is the number of columns in array WH available for workspace.
* @param {Complex128Array} WH - output matrix
* @param {integer} strideWH1 - stride of the first dimension of `WH`
* @param {integer} strideWH2 - stride of the second dimension of `WH`
* @param {NonNegativeInteger} offsetWH - starting index for `WH`
* @returns {Complex128Array} `WH`
*/
function zlaqr5( wantt, wantz, kacc22, N, ktop, kbot, nshfts, s, strideS, offsetS, H, strideH1, strideH2, offsetH, iloz, ihiz, Z, strideZ1, strideZ2, offsetZ, V, strideV1, strideV2, offsetV, U, strideU1, strideU2, offsetU, nv, WV, strideWV1, strideWV2, offsetWV, nh, WH, strideWH1, strideWH2, offsetWH ) {
	let ip, bmp22, ndcol, krcol, incol, mtop, mbot, jtop, jbot, jlen, jcol, jrow;
	const sv = reinterpret( s, 0 );
	let refR = NaN, refI = NaN, tst1, tst2, h11, h12, h21, h22, scl, dR, dI, aa, kms, m22;
	let nu, k1, i2, i4, t1R = NaN, t1I = NaN, t2R = NaN, t2I = NaN, t3R = NaN, t3I = NaN, sZ1 = NaN, sZ2 = NaN, oZ = NaN, bZ = NaN, j = NaN, k = NaN, m;

	// ktop and kbot and iloz and ihiz are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ktop += 1;
	kbot += 1;
	iloz += 1;
	ihiz += 1;

	// Quick return
	if ( nshfts < 2 ) {
		return WH;
	}
	if ( ktop >= kbot ) {
		return WH;
	}

	// Round down NSHFTS to nearest even
	const ns = nshfts - ( nshfts % 2 );

	const smlnum = SAFMIN * ( N / ULP );

	const accum = ( kacc22 === 1 ) || ( kacc22 === 2 );

	// Reinterpret complex arrays to Float64
	const Hv = reinterpret( H, 0 );
	const sH1 = strideH1 * 2;
	const sH2 = strideH2 * 2;
	const oH = offsetH * 2;
	const bH = oH - sH1 - sH2; // 1-based ( i, j ): bH + ( i * sH1 ) + ( j * sH2 )

	// Z is referenced only when wantz (every read of Zv is under `if ( wantz )`).
	const Zv = ( wantz ) ? reinterpret( Z, 0 ) : new Float64Array( 0 );
	if ( wantz ) {
		sZ1 = strideZ1 * 2;
		sZ2 = strideZ2 * 2;
		oZ = offsetZ * 2;
		bZ = oZ - sZ1 - sZ2; // 1-based ( i, j ): bZ + ( i * sZ1 ) + ( j * sZ2 )
	}

	const Vv = reinterpret( V, 0 );
	const sV1 = strideV1 * 2;
	const sV2 = strideV2 * 2;
	const oV = offsetV * 2;

	const Uv = reinterpret( U, 0 );
	const sU1 = strideU1 * 2;
	const sU2 = strideU2 * 2;
	const oU = offsetU * 2;
	const bU = oU - sU1 - sU2; // 1-based ( i, j ): bU + ( i * sU1 ) + ( j * sU2 )

	// Scratch for VT(3), beta, tau, alpha
	const VT = reinterpret( VTca, 0 );
	VT.fill( 0.0 );
	const betaV = reinterpret( betaCA, 0 );
	betaV.fill( 0.0 );
	const tauV = reinterpret( tauCA, 0 );
	tauV.fill( 0.0 );
	const alphaV = reinterpret( alphaCA, 0 );
	alphaV.fill( 0.0 );

	// Clear H(KTOP+2, KTOP) if applicable
	if ( ktop + 2 <= kbot ) {
		ip = bH + ( ( ktop + 2 ) * sH1 ) + ( ktop * sH2 );
		Hv[ ip ] = 0.0;
		Hv[ ip + 1 ] = 0.0;
	}

	const nbmps = ns / 2;
	const kdu = 4 * nbmps;

	// Main sweep loop
	for ( incol = ktop - 2 * nbmps + 1; incol <= kbot - 2; incol += 2 * nbmps ) {
		if ( accum ) {
			jtop = Math.max( ktop, incol );
		} else if ( wantt ) {
			jtop = 1;
		} else {
			jtop = ktop;
		}

		ndcol = incol + kdu;
		if ( accum ) {
			zlaset( 'all', kdu, kdu, CZERO, CONE, U, strideU1, strideU2, offsetU );
		}

		// Inner loop over reflector columns
		for ( krcol = incol; krcol <= Math.min( incol + 2 * nbmps - 1, kbot - 2 ); krcol++ ) {
			mtop = Math.max( 1, Math.floor( ( ktop - krcol ) / 2 ) + 1 );
			mbot = Math.min( nbmps, Math.floor( ( kbot - krcol - 1 ) / 2 ) );
			m22 = mbot + 1;
			bmp22 = ( mbot < nbmps ) && ( krcol + 2 * ( m22 - 1 ) === kbot - 2 );

			// Process the 2x2 bump at the bottom if needed
			if ( bmp22 ) {
				k = krcol + 2 * ( m22 - 1 );
				if ( k === ktop - 1 ) {
					SCALAR.re = sv[ 2 * ( offsetS + ( ( 2 * m22 - 2 ) * strideS ) ) ];
					SCALAR.im = sv[ ( 2 * ( offsetS + ( ( 2 * m22 - 2 ) * strideS ) ) ) + 1 ];
					SCALAR2.re = sv[ 2 * ( offsetS + ( ( 2 * m22 - 1 ) * strideS ) ) ];
					SCALAR2.im = sv[ ( 2 * ( offsetS + ( ( 2 * m22 - 1 ) * strideS ) ) ) + 1 ];
					zlaqr1( 2, H, strideH1, strideH2, offsetH + k * strideH1 + k * strideH2,
						SCALAR, SCALAR2,
						V, strideV1, offsetV + ( m22 - 1 ) * strideV2 );
					betaV[ 0 ] = Vv[ oV + ( m22 - 1 ) * sV2 ];
					betaV[ 1 ] = Vv[ oV + ( m22 - 1 ) * sV2 + 1 ];
					zlarfg( 2, betaCA, 0, V, strideV1, offsetV + strideV1 + ( m22 - 1 ) * strideV2, tauCA, 0 );

					// V(1, M22) = tau
					Vv[ oV + ( m22 - 1 ) * sV2 ] = tauV[ 0 ];
					Vv[ oV + ( m22 - 1 ) * sV2 + 1 ] = tauV[ 1 ];
				} else {
					betaV[ 0 ] = Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ];
					betaV[ 1 ] = Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ];
					Vv[ oV + sV1 + ( m22 - 1 ) * sV2 ] = Hv[ oH + ( k + 1 ) * sH1 + ( k - 1 ) * sH2 ];
					Vv[ oV + sV1 + ( m22 - 1 ) * sV2 + 1 ] = Hv[ oH + ( k + 1 ) * sH1 + ( k - 1 ) * sH2 + 1 ];
					zlarfg( 2, betaCA, 0, V, strideV1, offsetV + strideV1 + ( m22 - 1 ) * strideV2, tauCA, 0 );
					Vv[ oV + ( m22 - 1 ) * sV2 ] = tauV[ 0 ];
					Vv[ oV + ( m22 - 1 ) * sV2 + 1 ] = tauV[ 1 ];
					Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ] = betaV[ 0 ];
					Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ] = betaV[ 1 ];
					ip = bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 );
					Hv[ ip ] = 0.0;
					Hv[ ip + 1 ] = 0.0;
				}

				// Apply 2x2 reflector to columns
				t1R = Vv[ oV + ( m22 - 1 ) * sV2 ];
				t1I = Vv[ oV + ( m22 - 1 ) * sV2 + 1 ];

				// V(2, M22)
				const v2mR = Vv[ oV + sV1 + ( m22 - 1 ) * sV2 ]; // eslint-disable-line no-var
				const v2mI = Vv[ oV + sV1 + ( m22 - 1 ) * sV2 + 1 ]; // eslint-disable-line no-var

				// T2 = T1*CONJ(V(2,M22))
				t2R = t1R * v2mR + t1I * v2mI;
				t2I = t1I * v2mR - t1R * v2mI;

				// Apply from right (column update)
				for ( j = jtop; j <= Math.min( kbot, k + 3 ); j++ ) {
					ip = bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 );
					const hjk1R = Hv[ ip ]; // eslint-disable-line no-var
					const hjk1I = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 );
					const hjk2R = Hv[ ip ]; // eslint-disable-line no-var
					const hjk2I = Hv[ ip + 1 ]; // eslint-disable-line no-var

					// REFSUM = H(J,K+1) + V(2,M22)*H(J,K+2)
					refR = hjk1R + ( v2mR * hjk2R - v2mI * hjk2I );
					refI = hjk1I + ( v2mR * hjk2I + v2mI * hjk2R );

					// H(J,K+1) = H(J,K+1) - REFSUM*T1
					ip = bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 );
					Hv[ ip ] = hjk1R - ( refR * t1R - refI * t1I );
					Hv[ ip + 1 ] = hjk1I - ( refR * t1I + refI * t1R );

					// H(J,K+2) = H(J,K+2) - REFSUM*T2
					ip = bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 );
					Hv[ ip ] = hjk2R - ( refR * t2R - refI * t2I );
					Hv[ ip + 1 ] = hjk2I - ( refR * t2I + refI * t2R );
				}

				// Apply from left (row update)
				if ( accum ) {
					jbot = Math.min( ndcol, kbot );
				} else if ( wantt ) {
					jbot = N;
				} else {
					jbot = kbot;
				}
				// CONJ(V(1,M22))
				t1R = Vv[ oV + ( m22 - 1 ) * sV2 ];
				t1I = -Vv[ oV + ( m22 - 1 ) * sV2 + 1 ];
				t2R = t1R * v2mR - t1I * v2mI;
				t2I = t1R * v2mI + t1I * v2mR;

				for ( j = k + 1; j <= jbot; j++ ) {
					ip = bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 );
					const hk1jR = Hv[ ip ]; // eslint-disable-line no-var
					const hk1jI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 );
					const hk2jR = Hv[ ip ]; // eslint-disable-line no-var
					const hk2jI = Hv[ ip + 1 ]; // eslint-disable-line no-var

					// REFSUM = H(K+1,J) + CONJ(V(2,M22))*H(K+2,J)
					refR = hk1jR + ( v2mR * hk2jR + v2mI * hk2jI );
					refI = hk1jI + ( v2mR * hk2jI - v2mI * hk2jR );
					ip = bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 );
					Hv[ ip ] = hk1jR - ( refR * t1R - refI * t1I );
					Hv[ ip + 1 ] = hk1jI - ( refR * t1I + refI * t1R );
					ip = bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 );
					Hv[ ip ] = hk2jR - ( refR * t2R - refI * t2I );
					Hv[ ip + 1 ] = hk2jI - ( refR * t2I + refI * t2R );
				}

				// Deflation check
				if ( k >= ktop ) {
					ip = bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 );
					var hk1kR = Hv[ ip ]; // eslint-disable-line no-var
					var hk1kI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					if ( hk1kR !== 0.0 || hk1kI !== 0.0 ) {
						tst1 = cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 ) + cabs1( Hv, oH + k * sH1 + k * sH2 );
						if ( tst1 === 0.0 ) {
							if ( k >= ktop + 1 ) { tst1 += cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 2 ) * sH2 ); }
							if ( k >= ktop + 2 ) { tst1 += cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 3 ) * sH2 ); }
							if ( k >= ktop + 3 ) { tst1 += cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 4 ) * sH2 ); }
							if ( k <= kbot - 2 ) { tst1 += cabs1( Hv, oH + ( k + 1 ) * sH1 + k * sH2 ); }
							if ( k <= kbot - 3 ) { tst1 += cabs1( Hv, oH + ( k + 2 ) * sH1 + k * sH2 ); }
							if ( k <= kbot - 4 ) { tst1 += cabs1( Hv, oH + ( k + 3 ) * sH1 + k * sH2 ); }
						}
						if ( cabs1( Hv, oH + k * sH1 + ( k - 1 ) * sH2 ) <= maxnum( smlnum, ULP * tst1 ) ) {
							h12 = maxnum( cabs1( Hv, oH + k * sH1 + ( k - 1 ) * sH2 ), cabs1( Hv, oH + ( k - 1 ) * sH1 + k * sH2 ) );
							h21 = minnum( cabs1( Hv, oH + k * sH1 + ( k - 1 ) * sH2 ), cabs1( Hv, oH + ( k - 1 ) * sH1 + k * sH2 ) );

							// CABS1 of complex difference H(K-1,K-1) - H(K,K):
							dR = Hv[ oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 ] - Hv[ oH + k * sH1 + k * sH2 ];
							dI = Hv[ oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 + 1 ] - Hv[ oH + k * sH1 + k * sH2 + 1 ];
							aa = Math.abs( dR ) + Math.abs( dI );
							h11 = maxnum( cabs1( Hv, oH + k * sH1 + k * sH2 ), aa );
							h22 = minnum( cabs1( Hv, oH + k * sH1 + k * sH2 ), aa );
							scl = h11 + h12;
							tst2 = h22 * ( h11 / scl );
							if ( tst2 === 0.0 || h21 * ( h12 / scl ) <= maxnum( smlnum, ULP * tst2 ) ) {
								ip = bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 );
								Hv[ ip ] = 0.0;
								Hv[ ip + 1 ] = 0.0;
							}
						}
					}
				}

				// Accumulate transformation in U or Z
				if ( accum ) {
					kms = k - incol;
					t1R = Vv[ oV + ( m22 - 1 ) * sV2 ];
					t1I = Vv[ oV + ( m22 - 1 ) * sV2 + 1 ];
					for ( j = Math.max( 1, ktop - incol ); j <= kdu; j++ ) {
						ip = bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 );
						const ujk1R = Uv[ ip ]; // eslint-disable-line no-var
						const ujk1I = Uv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 );
						const ujk2R = Uv[ ip ]; // eslint-disable-line no-var
						const ujk2I = Uv[ ip + 1 ]; // eslint-disable-line no-var
						refR = t1R * ( ujk1R + ( v2mR * ujk2R - v2mI * ujk2I ) ) - t1I * ( ujk1I + ( v2mR * ujk2I + v2mI * ujk2R ) );
						refI = t1R * ( ujk1I + ( v2mR * ujk2I + v2mI * ujk2R ) ) + t1I * ( ujk1R + ( v2mR * ujk2R - v2mI * ujk2I ) );
						ip = bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 );
						Uv[ ip ] = ujk1R - refR;
						Uv[ ip + 1 ] = ujk1I - refI;

						// CONJ(V(2,M22))
						ip = bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 );
						Uv[ ip ] = ujk2R - ( refR * v2mR + refI * v2mI );
						Uv[ ip + 1 ] = ujk2I - ( -refR * v2mI + refI * v2mR );
					}
				} else if ( wantz ) {
					t1R = Vv[ oV + ( m22 - 1 ) * sV2 ];
					t1I = Vv[ oV + ( m22 - 1 ) * sV2 + 1 ];
					for ( j = iloz; j <= ihiz; j++ ) {
						ip = bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 );
						const zjk1R = Zv[ ip ]; // eslint-disable-line no-var
						const zjk1I = Zv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 );
						const zjk2R = Zv[ ip ]; // eslint-disable-line no-var
						const zjk2I = Zv[ ip + 1 ]; // eslint-disable-line no-var
						refR = t1R * ( zjk1R + ( v2mR * zjk2R - v2mI * zjk2I ) ) - t1I * ( zjk1I + ( v2mR * zjk2I + v2mI * zjk2R ) );
						refI = t1R * ( zjk1I + ( v2mR * zjk2I + v2mI * zjk2R ) ) + t1I * ( zjk1R + ( v2mR * zjk2R - v2mI * zjk2I ) );
						ip = bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 );
						Zv[ ip ] = zjk1R - refR;
						Zv[ ip + 1 ] = zjk1I - refI;
						ip = bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 );
						Zv[ ip ] = zjk2R - ( refR * v2mR + refI * v2mI );
						Zv[ ip + 1 ] = zjk2I - ( -refR * v2mI + refI * v2mR );
					}
				}
			}

			// Process the 3x3 bumps
			for ( m = mbot; m >= mtop; m-- ) {
				k = krcol + 2 * ( m - 1 );
				if ( k === ktop - 1 ) {
					SCALAR.re = sv[ 2 * ( offsetS + ( ( 2 * m - 2 ) * strideS ) ) ];
					SCALAR.im = sv[ ( 2 * ( offsetS + ( ( 2 * m - 2 ) * strideS ) ) ) + 1 ];
					SCALAR2.re = sv[ 2 * ( offsetS + ( ( 2 * m - 1 ) * strideS ) ) ];
					SCALAR2.im = sv[ ( 2 * ( offsetS + ( ( 2 * m - 1 ) * strideS ) ) ) + 1 ];
					zlaqr1( 3, H, strideH1, strideH2, offsetH + ( ktop - 1 ) * strideH1 + ( ktop - 1 ) * strideH2,
						SCALAR, SCALAR2,
						V, strideV1, offsetV + ( m - 1 ) * strideV2 );
					alphaV[ 0 ] = Vv[ oV + ( m - 1 ) * sV2 ];
					alphaV[ 1 ] = Vv[ oV + ( m - 1 ) * sV2 + 1 ];
					zlarfg( 3, alphaCA, 0, V, strideV1, offsetV + strideV1 + ( m - 1 ) * strideV2, tauCA, 0 );
					Vv[ oV + ( m - 1 ) * sV2 ] = tauV[ 0 ];
					Vv[ oV + ( m - 1 ) * sV2 + 1 ] = tauV[ 1 ];
				} else {
					// Delayed reflector application from previous pass
					t1R = Vv[ oV + ( m - 1 ) * sV2 ];
					t1I = Vv[ oV + ( m - 1 ) * sV2 + 1 ];
					var v2R = Vv[ oV + sV1 + ( m - 1 ) * sV2 ]; // eslint-disable-line no-var
					var v2I = Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ]; // eslint-disable-line no-var
					var v3R = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ]; // eslint-disable-line no-var
					var v3I = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ]; // eslint-disable-line no-var

					// T2 = T1*CONJ(V(2,M)), T3 = T1*CONJ(V(3,M))
					t2R = t1R * v2R + t1I * v2I;
					t2I = t1I * v2R - t1R * v2I;
					t3R = t1R * v3R + t1I * v3I;
					t3I = t1I * v3R - t1R * v3I;

					// Preliminary sweep of row K+3
					ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 );
					const hk3k2R = Hv[ ip ]; // eslint-disable-line no-var
					const hk3k2I = Hv[ ip + 1 ]; // eslint-disable-line no-var
					refR = v3R * hk3k2R - v3I * hk3k2I;
					refI = v3R * hk3k2I + v3I * hk3k2R;

					// H(K+3, K) = -REFSUM*T1
					ip = bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 );
					Hv[ ip ] = -( refR * t1R - refI * t1I );
					Hv[ ip + 1 ] = -( refR * t1I + refI * t1R );

					// H(K+3, K+1) = -REFSUM*T2
					ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 );
					Hv[ ip ] = -( refR * t2R - refI * t2I );
					Hv[ ip + 1 ] = -( refR * t2I + refI * t2R );

					// H(K+3, K+2) = H(K+3, K+2) - REFSUM*T3
					ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 );
					Hv[ ip ] = hk3k2R - ( refR * t3R - refI * t3I );
					Hv[ ip + 1 ] = hk3k2I - ( refR * t3I + refI * t3R );

					// Generate new reflector
					betaV[ 0 ] = Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ];
					betaV[ 1 ] = Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ];
					Vv[ oV + sV1 + ( m - 1 ) * sV2 ] = Hv[ oH + ( k + 1 ) * sH1 + ( k - 1 ) * sH2 ];
					Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ] = Hv[ oH + ( k + 1 ) * sH1 + ( k - 1 ) * sH2 + 1 ];
					Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ] = Hv[ oH + ( k + 2 ) * sH1 + ( k - 1 ) * sH2 ];
					Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ] = Hv[ oH + ( k + 2 ) * sH1 + ( k - 1 ) * sH2 + 1 ];
					zlarfg( 3, betaCA, 0, V, strideV1, offsetV + strideV1 + ( m - 1 ) * strideV2, tauCA, 0 );
					Vv[ oV + ( m - 1 ) * sV2 ] = tauV[ 0 ];
					Vv[ oV + ( m - 1 ) * sV2 + 1 ] = tauV[ 1 ];

					// Check whether to accept or recompute
					ip = bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 );
					const hk3k0R = Hv[ ip ]; // eslint-disable-line no-var
					const hk3k0I = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 );
					const hk3k1R = Hv[ ip ]; // eslint-disable-line no-var
					const hk3k1I = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 2 ) * sH2 );
					const hk3k2bR = Hv[ ip ]; // eslint-disable-line no-var
					const hk3k2bI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					if ( ( hk3k0R !== 0.0 || hk3k0I !== 0.0 ) || ( hk3k1R !== 0.0 || hk3k1I !== 0.0 ) || ( hk3k2bR === 0.0 && hk3k2bI === 0.0 ) ) {
						// Accept
						Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ] = betaV[ 0 ];
						Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ] = betaV[ 1 ];
						ip = bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 );
						Hv[ ip ] = 0.0;
						Hv[ ip + 1 ] = 0.0;
						ip = bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 );
						Hv[ ip ] = 0.0;
						Hv[ ip + 1 ] = 0.0;
					} else {
						// Recompute
						SCALAR.re = sv[ 2 * ( offsetS + ( ( 2 * m - 2 ) * strideS ) ) ];
						SCALAR.im = sv[ ( 2 * ( offsetS + ( ( 2 * m - 2 ) * strideS ) ) ) + 1 ];
						SCALAR2.re = sv[ 2 * ( offsetS + ( ( 2 * m - 1 ) * strideS ) ) ];
						SCALAR2.im = sv[ ( 2 * ( offsetS + ( ( 2 * m - 1 ) * strideS ) ) ) + 1 ];
						zlaqr1( 3, H, strideH1, strideH2, offsetH + k * strideH1 + k * strideH2,
							SCALAR, SCALAR2,
							VTca, 1, 0 );
						alphaV[ 0 ] = VT[ 0 ];
						alphaV[ 1 ] = VT[ 1 ];
						zlarfg( 3, alphaCA, 0, VTca, 1, 1, tauCA, 0 );

						// Check if the recomputed version is better

						// REFSUM = H(K+1,K) + CONJ(VT(2))*H(K+2,K)
						ip = bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 );
						var hk1kR = Hv[ ip ]; // eslint-disable-line no-var
						var hk1kI = Hv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 );
						const hk2kR = Hv[ ip ]; // eslint-disable-line no-var
						const hk2kI = Hv[ ip + 1 ]; // eslint-disable-line no-var
						// Fortran: REFSUM = H(K+1,K) + DCONJG(VT(2))*H(K+2,K)
						refR = hk1kR + ( VT[ 2 ] * hk2kR + VT[ 3 ] * hk2kI );
						refI = hk1kI + ( VT[ 2 ] * hk2kI - VT[ 3 ] * hk2kR );

						// T1c = CONJ(VT(1))
						const cT1R = tauV[ 0 ]; // eslint-disable-line no-var
						const cT1I = -tauV[ 1 ]; // eslint-disable-line no-var

						// T2c = T1c*VT(2)
						const cT2R = cT1R * VT[ 2 ] - cT1I * VT[ 3 ]; // eslint-disable-line no-var
						const cT2I = cT1R * VT[ 3 ] + cT1I * VT[ 2 ]; // eslint-disable-line no-var

						// T3c = T1c*VT(3)
						const cT3R = cT1R * VT[ 4 ] - cT1I * VT[ 5 ]; // eslint-disable-line no-var
						const cT3I = cT1R * VT[ 5 ] + cT1I * VT[ 4 ]; // eslint-disable-line no-var

						// Check: CABS1(H(K+2,K)-REFSUM*T2) + CABS1(REFSUM*T3) > ULP*(CABS1(H(K,K))+...)
						const rt2R = refR * cT2R - refI * cT2I; // eslint-disable-line no-var
						const rt2I = refR * cT2I + refI * cT2R; // eslint-disable-line no-var
						const rt3R = refR * cT3R - refI * cT3I; // eslint-disable-line no-var
						const rt3I = refR * cT3I + refI * cT3R; // eslint-disable-line no-var
						const chk2 = hk2kR - rt2R; // eslint-disable-line no-var
						const chk2i = hk2kI - rt2I; // eslint-disable-line no-var

						if ( ( Math.abs( chk2 ) + Math.abs( chk2i ) + Math.abs( rt3R ) + Math.abs( rt3I ) ) >
							ULP * ( cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 ) + cabs1( Hv, oH + k * sH1 + k * sH2 ) + cabs1( Hv, oH + ( k + 1 ) * sH1 + ( k + 1 ) * sH2 ) ) ) {
							// Accept original
							Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ] = betaV[ 0 ];
							Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ] = betaV[ 1 ];
							ip = bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 );
							Hv[ ip ] = 0.0;
							Hv[ ip + 1 ] = 0.0;
							ip = bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 );
							Hv[ ip ] = 0.0;
							Hv[ ip + 1 ] = 0.0;
						} else {
							// Use recomputed
							Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ] = hk1kR - ( refR * cT1R - refI * cT1I );
							Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ] = hk1kI - ( refR * cT1I + refI * cT1R );
							ip = bH + ( ( k + 2 ) * sH1 ) + ( k * sH2 );
							Hv[ ip ] = 0.0;
							Hv[ ip + 1 ] = 0.0;
							ip = bH + ( ( k + 3 ) * sH1 ) + ( k * sH2 );
							Hv[ ip ] = 0.0;
							Hv[ ip + 1 ] = 0.0;
							Vv[ oV + ( m - 1 ) * sV2 ] = tauV[ 0 ];
							Vv[ oV + ( m - 1 ) * sV2 + 1 ] = tauV[ 1 ];
							Vv[ oV + sV1 + ( m - 1 ) * sV2 ] = VT[ 2 ];
							Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ] = VT[ 3 ];
							Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ] = VT[ 4 ];
							Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ] = VT[ 5 ];
						}
					}
				}

				// Apply 3x3 reflector from right (column update for rows JTOP..min(KBOT,K+3))
				t1R = Vv[ oV + ( m - 1 ) * sV2 ];
				t1I = Vv[ oV + ( m - 1 ) * sV2 + 1 ];
				v2R = Vv[ oV + sV1 + ( m - 1 ) * sV2 ];
				v2I = Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ];
				v3R = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ];
				v3I = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ];

				t2R = t1R * v2R + t1I * v2I; // T1*CONJ(V2)
				t2I = t1I * v2R - t1R * v2I;
				t3R = t1R * v3R + t1I * v3I; // T1*CONJ(V3)
				t3I = t1I * v3R - t1R * v3I;

				for ( j = jtop; j <= Math.min( kbot, k + 3 ); j++ ) {
					ip = bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 );
					const hjk1cR = Hv[ ip ]; // eslint-disable-line no-var
					const hjk1cI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 );
					const hjk2cR = Hv[ ip ]; // eslint-disable-line no-var
					const hjk2cI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( j * sH1 ) + ( ( k + 3 ) * sH2 );
					const hjk3cR = Hv[ ip ]; // eslint-disable-line no-var
					const hjk3cI = Hv[ ip + 1 ]; // eslint-disable-line no-var

					// REFSUM = H(J,K+1) + V(2,M)*H(J,K+2) + V(3,M)*H(J,K+3)
					refR = hjk1cR + ( v2R * hjk2cR - v2I * hjk2cI ) + ( v3R * hjk3cR - v3I * hjk3cI );
					refI = hjk1cI + ( v2R * hjk2cI + v2I * hjk2cR ) + ( v3R * hjk3cI + v3I * hjk3cR );
					ip = bH + ( j * sH1 ) + ( ( k + 1 ) * sH2 );
					Hv[ ip ] = hjk1cR - ( refR * t1R - refI * t1I );
					Hv[ ip + 1 ] = hjk1cI - ( refR * t1I + refI * t1R );
					ip = bH + ( j * sH1 ) + ( ( k + 2 ) * sH2 );
					Hv[ ip ] = hjk2cR - ( refR * t2R - refI * t2I );
					Hv[ ip + 1 ] = hjk2cI - ( refR * t2I + refI * t2R );
					ip = bH + ( j * sH1 ) + ( ( k + 3 ) * sH2 );
					Hv[ ip ] = hjk3cR - ( refR * t3R - refI * t3I );
					Hv[ ip + 1 ] = hjk3cI - ( refR * t3I + refI * t3R );
				}

				// Apply 3x3 reflector from left (row update for H(K+1, K+1))
				// CONJ(V(1,M))
				var ct1R = Vv[ oV + ( m - 1 ) * sV2 ]; // eslint-disable-line no-var
				var ct1I = -Vv[ oV + ( m - 1 ) * sV2 + 1 ]; // eslint-disable-line no-var
				var ct2R = ct1R * v2R - ct1I * v2I; // eslint-disable-line no-var
				var ct2I = ct1R * v2I + ct1I * v2R; // eslint-disable-line no-var
				var ct3R = ct1R * v3R - ct1I * v3I; // eslint-disable-line no-var
				var ct3I = ct1R * v3I + ct1I * v3R; // eslint-disable-line no-var

				// Row update for column K+1 only (the special column)
				ip = bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 );
				const hk1k1cR = Hv[ ip ]; // eslint-disable-line no-var
				const hk1k1cI = Hv[ ip + 1 ]; // eslint-disable-line no-var
				ip = bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 );
				const hk2k1cR = Hv[ ip ]; // eslint-disable-line no-var
				const hk2k1cI = Hv[ ip + 1 ]; // eslint-disable-line no-var
				ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 );
				const hk3k1cR = Hv[ ip ]; // eslint-disable-line no-var
				const hk3k1cI = Hv[ ip + 1 ]; // eslint-disable-line no-var

				// REFSUM = H(K+1,K+1) + CONJ(V(2,M))*H(K+2,K+1) + CONJ(V(3,M))*H(K+3,K+1)
				refR = hk1k1cR + ( v2R * hk2k1cR + v2I * hk2k1cI ) + ( v3R * hk3k1cR + v3I * hk3k1cI );
				refI = hk1k1cI + ( v2R * hk2k1cI - v2I * hk2k1cR ) + ( v3R * hk3k1cI - v3I * hk3k1cR );
				ip = bH + ( ( k + 1 ) * sH1 ) + ( ( k + 1 ) * sH2 );
				Hv[ ip ] = hk1k1cR - ( refR * ct1R - refI * ct1I );
				Hv[ ip + 1 ] = hk1k1cI - ( refR * ct1I + refI * ct1R );
				ip = bH + ( ( k + 2 ) * sH1 ) + ( ( k + 1 ) * sH2 );
				Hv[ ip ] = hk2k1cR - ( refR * ct2R - refI * ct2I );
				Hv[ ip + 1 ] = hk2k1cI - ( refR * ct2I + refI * ct2R );
				ip = bH + ( ( k + 3 ) * sH1 ) + ( ( k + 1 ) * sH2 );
				Hv[ ip ] = hk3k1cR - ( refR * ct3R - refI * ct3I );
				Hv[ ip + 1 ] = hk3k1cI - ( refR * ct3I + refI * ct3R );

				// Deflation check
				if ( k >= ktop ) {
					if ( Hv[ oH + k * sH1 + ( k - 1 ) * sH2 ] !== 0.0 || Hv[ oH + k * sH1 + ( k - 1 ) * sH2 + 1 ] !== 0.0 ) {
						tst1 = cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 ) + cabs1( Hv, oH + k * sH1 + k * sH2 );
						if ( tst1 === 0.0 ) {
							if ( k >= ktop + 1 ) { tst1 += cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 2 ) * sH2 ); }
							if ( k >= ktop + 2 ) { tst1 += cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 3 ) * sH2 ); }
							if ( k >= ktop + 3 ) { tst1 += cabs1( Hv, oH + ( k - 1 ) * sH1 + ( k - 4 ) * sH2 ); }
							if ( k <= kbot - 2 ) { tst1 += cabs1( Hv, oH + ( k + 1 ) * sH1 + k * sH2 ); }
							if ( k <= kbot - 3 ) { tst1 += cabs1( Hv, oH + ( k + 2 ) * sH1 + k * sH2 ); }
							if ( k <= kbot - 4 ) { tst1 += cabs1( Hv, oH + ( k + 3 ) * sH1 + k * sH2 ); }
						}
						if ( cabs1( Hv, oH + k * sH1 + ( k - 1 ) * sH2 ) <= maxnum( smlnum, ULP * tst1 ) ) {
							h12 = maxnum( cabs1( Hv, oH + k * sH1 + ( k - 1 ) * sH2 ), cabs1( Hv, oH + ( k - 1 ) * sH1 + k * sH2 ) );
							h21 = minnum( cabs1( Hv, oH + k * sH1 + ( k - 1 ) * sH2 ), cabs1( Hv, oH + ( k - 1 ) * sH1 + k * sH2 ) );
							dR = Hv[ oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 ] - Hv[ oH + k * sH1 + k * sH2 ];
							dI = Hv[ oH + ( k - 1 ) * sH1 + ( k - 1 ) * sH2 + 1 ] - Hv[ oH + k * sH1 + k * sH2 + 1 ];
							h11 = maxnum( cabs1( Hv, oH + k * sH1 + k * sH2 ), Math.abs( dR ) + Math.abs( dI ) );
							h22 = minnum( cabs1( Hv, oH + k * sH1 + k * sH2 ), Math.abs( dR ) + Math.abs( dI ) );
							scl = h11 + h12;
							tst2 = h22 * ( h11 / scl );
							if ( tst2 === 0.0 || h21 * ( h12 / scl ) <= maxnum( smlnum, ULP * tst2 ) ) {
								ip = bH + ( ( k + 1 ) * sH1 ) + ( k * sH2 );
								Hv[ ip ] = 0.0;
								Hv[ ip + 1 ] = 0.0;
							}
						}
					}
				}
			}

			// Row update: apply CONJ(V) reflectors from left
			if ( accum ) {
				jbot = Math.min( ndcol, kbot );
			} else if ( wantt ) {
				jbot = N;
			} else {
				jbot = kbot;
			}

			for ( m = mbot; m >= mtop; m-- ) {
				k = krcol + 2 * ( m - 1 );
				ct1R = Vv[ oV + ( m - 1 ) * sV2 ];
				ct1I = -Vv[ oV + ( m - 1 ) * sV2 + 1 ]; // CONJ(V(1,M))
				v2R = Vv[ oV + sV1 + ( m - 1 ) * sV2 ];
				v2I = Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ];
				v3R = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ];
				v3I = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ];
				ct2R = ct1R * v2R - ct1I * v2I;
				ct2I = ct1R * v2I + ct1I * v2R;
				ct3R = ct1R * v3R - ct1I * v3I;
				ct3I = ct1R * v3I + ct1I * v3R;

				for ( j = Math.max( ktop, krcol + 2 * m ); j <= jbot; j++ ) {
					ip = bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 );
					const hk1jdR = Hv[ ip ]; // eslint-disable-line no-var
					const hk1jdI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 );
					const hk2jdR = Hv[ ip ]; // eslint-disable-line no-var
					const hk2jdI = Hv[ ip + 1 ]; // eslint-disable-line no-var
					ip = bH + ( ( k + 3 ) * sH1 ) + ( j * sH2 );
					const hk3jdR = Hv[ ip ]; // eslint-disable-line no-var
					const hk3jdI = Hv[ ip + 1 ]; // eslint-disable-line no-var

					// REFSUM = H(K+1,J) + CONJ(V(2,M))*H(K+2,J) + CONJ(V(3,M))*H(K+3,J)
					refR = hk1jdR + ( v2R * hk2jdR + v2I * hk2jdI ) + ( v3R * hk3jdR + v3I * hk3jdI );
					refI = hk1jdI + ( v2R * hk2jdI - v2I * hk2jdR ) + ( v3R * hk3jdI - v3I * hk3jdR );
					ip = bH + ( ( k + 1 ) * sH1 ) + ( j * sH2 );
					Hv[ ip ] = hk1jdR - ( refR * ct1R - refI * ct1I );
					Hv[ ip + 1 ] = hk1jdI - ( refR * ct1I + refI * ct1R );
					ip = bH + ( ( k + 2 ) * sH1 ) + ( j * sH2 );
					Hv[ ip ] = hk2jdR - ( refR * ct2R - refI * ct2I );
					Hv[ ip + 1 ] = hk2jdI - ( refR * ct2I + refI * ct2R );
					ip = bH + ( ( k + 3 ) * sH1 ) + ( j * sH2 );
					Hv[ ip ] = hk3jdR - ( refR * ct3R - refI * ct3I );
					Hv[ ip + 1 ] = hk3jdI - ( refR * ct3I + refI * ct3R );
				}
			}

			// Update U or Z
			if ( accum ) {
				for ( m = mbot; m >= mtop; m-- ) {
					k = krcol + 2 * ( m - 1 );
					kms = k - incol;
					i2 = Math.max( 1, ktop - incol );
					i2 = Math.max( i2, kms - ( krcol - incol ) + 1 );
					i4 = Math.min( kdu, krcol + 2 * ( mbot - 1 ) - incol + 5 );
					t1R = Vv[ oV + ( m - 1 ) * sV2 ];
					t1I = Vv[ oV + ( m - 1 ) * sV2 + 1 ];
					v2R = Vv[ oV + sV1 + ( m - 1 ) * sV2 ];
					v2I = Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ];
					v3R = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ];
					v3I = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ];
					t2R = t1R * v2R + t1I * v2I; // T1*CONJ(V2)
					t2I = t1I * v2R - t1R * v2I;
					t3R = t1R * v3R + t1I * v3I; // T1*CONJ(V3)
					t3I = t1I * v3R - t1R * v3I;
					for ( j = i2; j <= i4; j++ ) {
						ip = bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 );
						const ujk1dR = Uv[ ip ]; // eslint-disable-line no-var
						const ujk1dI = Uv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 );
						const ujk2dR = Uv[ ip ]; // eslint-disable-line no-var
						const ujk2dI = Uv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bU + ( j * sU1 ) + ( ( kms + 3 ) * sU2 );
						const ujk3dR = Uv[ ip ]; // eslint-disable-line no-var
						const ujk3dI = Uv[ ip + 1 ]; // eslint-disable-line no-var
						refR = ujk1dR + ( v2R * ujk2dR - v2I * ujk2dI ) + ( v3R * ujk3dR - v3I * ujk3dI );
						refI = ujk1dI + ( v2R * ujk2dI + v2I * ujk2dR ) + ( v3R * ujk3dI + v3I * ujk3dR );
						ip = bU + ( j * sU1 ) + ( ( kms + 1 ) * sU2 );
						Uv[ ip ] = ujk1dR - ( refR * t1R - refI * t1I );
						Uv[ ip + 1 ] = ujk1dI - ( refR * t1I + refI * t1R );
						ip = bU + ( j * sU1 ) + ( ( kms + 2 ) * sU2 );
						Uv[ ip ] = ujk2dR - ( refR * t2R - refI * t2I );
						Uv[ ip + 1 ] = ujk2dI - ( refR * t2I + refI * t2R );
						ip = bU + ( j * sU1 ) + ( ( kms + 3 ) * sU2 );
						Uv[ ip ] = ujk3dR - ( refR * t3R - refI * t3I );
						Uv[ ip + 1 ] = ujk3dI - ( refR * t3I + refI * t3R );
					}
				}
			} else if ( wantz ) {
				for ( m = mbot; m >= mtop; m-- ) {
					k = krcol + 2 * ( m - 1 );
					t1R = Vv[ oV + ( m - 1 ) * sV2 ];
					t1I = Vv[ oV + ( m - 1 ) * sV2 + 1 ];
					v2R = Vv[ oV + sV1 + ( m - 1 ) * sV2 ];
					v2I = Vv[ oV + sV1 + ( m - 1 ) * sV2 + 1 ];
					v3R = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 ];
					v3I = Vv[ oV + 2 * sV1 + ( m - 1 ) * sV2 + 1 ];
					t2R = t1R * v2R + t1I * v2I;
					t2I = t1I * v2R - t1R * v2I;
					t3R = t1R * v3R + t1I * v3I;
					t3I = t1I * v3R - t1R * v3I;
					for ( j = iloz; j <= ihiz; j++ ) {
						ip = bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 );
						const zjk1dR = Zv[ ip ]; // eslint-disable-line no-var
						const zjk1dI = Zv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 );
						const zjk2dR = Zv[ ip ]; // eslint-disable-line no-var
						const zjk2dI = Zv[ ip + 1 ]; // eslint-disable-line no-var
						ip = bZ + ( j * sZ1 ) + ( ( k + 3 ) * sZ2 );
						const zjk3dR = Zv[ ip ]; // eslint-disable-line no-var
						const zjk3dI = Zv[ ip + 1 ]; // eslint-disable-line no-var
						refR = zjk1dR + ( v2R * zjk2dR - v2I * zjk2dI ) + ( v3R * zjk3dR - v3I * zjk3dI );
						refI = zjk1dI + ( v2R * zjk2dI + v2I * zjk2dR ) + ( v3R * zjk3dI + v3I * zjk3dR );
						ip = bZ + ( j * sZ1 ) + ( ( k + 1 ) * sZ2 );
						Zv[ ip ] = zjk1dR - ( refR * t1R - refI * t1I );
						Zv[ ip + 1 ] = zjk1dI - ( refR * t1I + refI * t1R );
						ip = bZ + ( j * sZ1 ) + ( ( k + 2 ) * sZ2 );
						Zv[ ip ] = zjk2dR - ( refR * t2R - refI * t2I );
						Zv[ ip + 1 ] = zjk2dI - ( refR * t2I + refI * t2R );
						ip = bZ + ( j * sZ1 ) + ( ( k + 3 ) * sZ2 );
						Zv[ ip ] = zjk3dR - ( refR * t3R - refI * t3I );
						Zv[ ip + 1 ] = zjk3dI - ( refR * t3I + refI * t3R );
					}
				}
			}
		} // end krcol loop

		// Horizontal/vertical multiply with accumulated U if needed
		if ( accum ) {
			let jtopAcc; // eslint-disable-line no-var
			let jbotAcc; // eslint-disable-line no-var
			if ( wantt ) {
				jtopAcc = 1;
				jbotAcc = N;
			} else {
				jtopAcc = ktop;
				jbotAcc = kbot;
			}
			k1 = Math.max( 1, ktop - incol );
			nu = ( kdu - Math.max( 0, ndcol - kbot ) ) - k1 + 1;

			// Horizontal multiply
			for ( jcol = Math.min( ndcol, kbot ) + 1; jcol <= jbotAcc; jcol += nh ) {
				jlen = Math.min( nh, jbotAcc - jcol + 1 );
				zgemm( 'conjugate-transpose', 'no-transpose', nu, jlen, nu, CONE, U, strideU1, strideU2, offsetU + ( k1 - 1 ) * strideU1 + ( k1 - 1 ) * strideU2, H, strideH1, strideH2, offsetH + ( incol + k1 - 1 ) * strideH1 + ( jcol - 1 ) * strideH2, CZERO, WH, strideWH1, strideWH2, offsetWH );
				zlacpy( 'all', nu, jlen, WH, strideWH1, strideWH2, offsetWH, H, strideH1, strideH2, offsetH + ( incol + k1 - 1 ) * strideH1 + ( jcol - 1 ) * strideH2 );
			}

			// Vertical multiply
			for ( jrow = jtopAcc; jrow <= Math.max( ktop, incol ) - 1; jrow += nv ) {
				jlen = Math.min( nv, Math.max( ktop, incol ) - jrow );
				zgemm( 'no-transpose', 'no-transpose', jlen, nu, nu, CONE, H, strideH1, strideH2, offsetH + ( jrow - 1 ) * strideH1 + ( incol + k1 - 1 ) * strideH2, U, strideU1, strideU2, offsetU + ( k1 - 1 ) * strideU1 + ( k1 - 1 ) * strideU2, CZERO, WV, strideWV1, strideWV2, offsetWV );
				zlacpy( 'all', jlen, nu, WV, strideWV1, strideWV2, offsetWV, H, strideH1, strideH2, offsetH + ( jrow - 1 ) * strideH1 + ( incol + k1 - 1 ) * strideH2 );
			}

			// Z multiply
			if ( wantz ) {
				for ( jrow = iloz; jrow <= ihiz; jrow += nv ) {
					jlen = Math.min( nv, ihiz - jrow + 1 );
					zgemm( 'no-transpose', 'no-transpose', jlen, nu, nu, CONE, Z, strideZ1, strideZ2, offsetZ + ( jrow - 1 ) * strideZ1 + ( incol + k1 - 1 ) * strideZ2, U, strideU1, strideU2, offsetU + ( k1 - 1 ) * strideU1 + ( k1 - 1 ) * strideU2, CZERO, WV, strideWV1, strideWV2, offsetWV );
					zlacpy( 'all', jlen, nu, WV, strideWV1, strideWV2, offsetWV, Z, strideZ1, strideZ2, offsetZ + ( jrow - 1 ) * strideZ1 + ( incol + k1 - 1 ) * strideZ2 );
				}
			}
		}
	} // end incol loop
	return WH;
}


// EXPORTS //

export default zlaqr5;
