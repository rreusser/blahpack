/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-shadow */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zladiv from '../../zladiv/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const CZERO = new Complex128( 0.0, 0.0 );
const CONE = new Complex128( 1.0, 0.0 );

// Scratch Complex128Array buffers for zladiv calls:
const ZLADIV_X = new Complex128Array( 1 );
const ZLADIV_Y = new Complex128Array( 1 );
const ZLADIV_OUT = new Complex128Array( 1 );
const ZLADIV_Xv = reinterpret( ZLADIV_X, 0 );
const ZLADIV_Yv = reinterpret( ZLADIV_Y, 0 );
const ZLADIV_OUTv = reinterpret( ZLADIV_OUT, 0 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SALPHA = new Float64Array( 2 );
const BCOEFF = new Float64Array( 2 );
const SUM = new Float64Array( 2 );
const D_ZTGEVC = new Float64Array( 2 );
const CA = new Float64Array( 2 );
const CB = new Float64Array( 2 );


// FUNCTIONS //

/**
* ABS1: |re| + |im| (cheap complex absolute value).
*
* @private
* @param {Float64Array} arr - interleaved complex array
* @param {integer} idx - index of real part
* @returns {number} |re| + |im|
*/
function abs1( arr, idx ) {
	return Math.abs( arr[ idx ] ) + Math.abs( arr[ idx + 1 ] );
}


// MAIN //

/**
* Compute some or all of the right and/or left eigenvectors of a pair of
* complex upper triangular matrices (S, P).
*
* Matrix pair (S, P) must be in generalized Schur form (both upper triangular).
* P must have real non-negative diagonal entries.
*
* SIDE = 'R': right eigenvectors only
* SIDE = 'L': left eigenvectors only
* SIDE = 'B': right and left eigenvectors
*
* HOWMNY = 'A': compute all eigenvectors
* HOWMNY = 'B': compute all eigenvectors and backtransform using VL/VR
* HOWMNY = 'S': compute selected eigenvectors (specified by SELECT)
*
* @private
* @param {('left'|'right'|'both')} side - `'right'`, `'left'`, or `'both'`
* @param {('all'|'backtransform'|'selected')} howmny - `'all'`, `'backtransform'`, or `'selected'`
* @param {Uint8Array} SELECT - logical array of length N (used when howmny=`'selected'`)
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - offset for SELECT
* @param {NonNegativeInteger} N - order of matrices
* @param {Complex128Array} S - upper triangular matrix
* @param {integer} strideS1 - first dim stride of S (complex elements)
* @param {integer} strideS2 - second dim stride of S (complex elements)
* @param {NonNegativeInteger} offsetS - starting index for S (complex elements)
* @param {Complex128Array} P - upper triangular matrix with real diagonal
* @param {integer} strideP1 - first dim stride of P (complex elements)
* @param {integer} strideP2 - second dim stride of P (complex elements)
* @param {NonNegativeInteger} offsetP - starting index for P (complex elements)
* @param {Complex128Array} VL - left eigenvectors (modified in-place)
* @param {integer} strideVL1 - first dim stride of VL (complex elements)
* @param {integer} strideVL2 - second dim stride of VL (complex elements)
* @param {NonNegativeInteger} offsetVL - starting index for VL (complex elements)
* @param {Complex128Array} VR - right eigenvectors (modified in-place)
* @param {integer} strideVR1 - first dim stride of VR (complex elements)
* @param {integer} strideVR2 - second dim stride of VR (complex elements)
* @param {NonNegativeInteger} offsetVR - starting index for VR (complex elements)
* @param {NonNegativeInteger} mm - number of columns in VL/VR
* @param {Int32Array} M - output: number of eigenvectors computed (M[0])
* @param {Complex128Array} WORK - workspace (length >= 2*N)
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace (length >= 2*N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - offset for RWORK
* @returns {integer} 0 on success
*/
function ztgevc( side, howmny, SELECT, strideSELECT, offsetSELECT, N, S, strideS1, strideS2, offsetS, P, strideP1, strideP2, offsetP, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, mm, M, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let acoefa, acoeff, bcoefa, sumaRe, sumaIm, sumbRe, sumbIm, ilcomp, anorm;
	let bnorm, scale, sbeta, dmin, temp, xmax, ieig, isrc, ibeg, iend, idx2;
	let sjjr, sjji, pjjr, pjji, big, lsa, lsb, idx, srr, sri, prr, pri, je, jr;
	let im, sr, si, pr, pi, dr, di, tr, ti, wr, wi, j, i;

	const compl = ( side === 'left' || side === 'both' );
	const compr = ( side === 'right' || side === 'both' );
	const ilback = ( howmny === 'backtransform' );
	const ilall = ( howmny === 'all' || howmny === 'backtransform' );

	if ( N === 0 ) {
		M[ 0 ] = 0;
		return 0;
	}

	// Count the number of eigenvectors to compute
	if ( ilall ) {
		im = N;
	} else {
		im = 0;
		for ( j = 0; j < N; j++ ) {
			if ( SELECT[ offsetSELECT + (j * strideSELECT) ] ) {
				im += 1;
			}
		}
	}

	M[ 0 ] = im;

	// Get Float64Array views for direct element access
	const Sv = reinterpret( S, 0 );
	const Pv = reinterpret( P, 0 );
	const VLv = reinterpret( VL, 0 );
	const VRv = reinterpret( VR, 0 );
	const WORKv = reinterpret( WORK, 0 );
	const oW = offsetWork * 2;
	const sW = strideWork * 2;

	// Convert complex-element strides/offsets to Float64 units
	const sS1 = strideS1 * 2;
	const sS2 = strideS2 * 2;
	const oS = offsetS * 2;
	const sP1 = strideP1 * 2;
	const sP2 = strideP2 * 2;
	const oP = offsetP * 2;
	const sVL1 = strideVL1 * 2;
	const sVL2 = strideVL2 * 2;
	const oVL = offsetVL * 2;
	const sVR1 = strideVR1 * 2;
	const sVR2 = strideVR2 * 2;
	const oVR = offsetVR * 2;

	// Machine constants
	const safmin = dlamch( 'safe-minimum' );
	big = ONE / safmin;
	const ulp = dlamch( 'epsilon' ) * dlamch( 'base' );
	const small = safmin * N / ulp;
	big = ONE / small;
	const bignum = ONE / ( safmin * N );

	// Compute norms of S and P
	anorm = abs1( Sv, oS );
	bnorm = abs1( Pv, oP );
	RWORK[ offsetRWork ] = ZERO;
	RWORK[ offsetRWork + (N * strideRWork) ] = ZERO;
	for ( j = 1; j < N; j++ ) {
		RWORK[ offsetRWork + (j * strideRWork) ] = ZERO;
		RWORK[ offsetRWork + (( N + j ) * strideRWork) ] = ZERO;
		for ( i = 0; i < j; i++ ) {
			RWORK[ offsetRWork + (j * strideRWork) ] += abs1( Sv, oS + (i * sS1) + (j * sS2) );
			RWORK[ offsetRWork + (( N + j ) * strideRWork) ] += abs1( Pv, oP + (i * sP1) + (j * sP2) );
		}
		anorm = maxnum( anorm, RWORK[ offsetRWork + (j * strideRWork) ] + abs1( Sv, oS + (j * sS1) + (j * sS2) ) );
		bnorm = maxnum( bnorm, RWORK[ offsetRWork + (( N + j ) * strideRWork) ] + abs1( Pv, oP + (j * sP1) + (j * sP2) ) );
	}

	const ascale = ONE / maxnum( anorm, safmin );
	const bscale = ONE / maxnum( bnorm, safmin );

	// Temporary complex scalars
	const salpha = SALPHA;
	const bcoeff = BCOEFF;
	const sum = SUM;
	const d = D_ZTGEVC;
	const ca = CA;
	const cb = CB;

	// ========================

	// LEFT EIGENVECTORS

	// ========================
	if ( compl ) {
		ieig = 0;

		for ( je = 0; je < N; je++ ) {
			if ( ilall ) {
				ilcomp = true;
			} else {
				ilcomp = SELECT[ offsetSELECT + (je * strideSELECT) ];
			}
			if ( !ilcomp ) {
				continue;
			}
			ieig += 1;

			idx = oS + (je * sS1) + (je * sS2);
			idx2 = oP + (je * sP1) + (je * sP2);

			if ( abs1( Sv, idx ) <= safmin && Math.abs( Pv[ idx2 ] ) <= safmin ) {
				// Zero eigenvalue - set eigenvector to unit vector
				for ( jr = 0; jr < N; jr++ ) {
					VLv[ oVL + (jr * sVL1) + (( ieig - 1 ) * sVL2) ] = 0.0;
					VLv[ oVL + (jr * sVL1) + (( ieig - 1 ) * sVL2) + 1 ] = 0.0;
				}
				VLv[ oVL + (( ieig - 1 ) * sVL1) + (( ieig - 1 ) * sVL2) ] = 1.0;
				VLv[ oVL + (( ieig - 1 ) * sVL1) + (( ieig - 1 ) * sVL2) + 1 ] = 0.0;
				continue;
			}

			// Compute scaling
			temp = ONE / maxnum( maxnum( abs1( Sv, idx ) * ascale, Math.abs( Pv[ idx2 ] ) * bscale ), safmin );
			tr = mixed.rmulRe( temp, Sv[ idx ], Sv[ idx + 1 ] );
			ti = mixed.rmulIm( temp, Sv[ idx ], Sv[ idx + 1 ] );
			salpha[ 0 ] = mixed.rmulRe( ascale, tr, ti );
			salpha[ 1 ] = mixed.rmulIm( ascale, tr, ti );
			sbeta = ( temp * Pv[ idx2 ] ) * bscale;
			acoeff = sbeta * ascale;
			bcoeff[ 0 ] = mixed.rmulRe( bscale, salpha[ 0 ], salpha[ 1 ] );
			bcoeff[ 1 ] = mixed.rmulIm( bscale, salpha[ 0 ], salpha[ 1 ] );

			// Scale to avoid overflow
			lsa = Math.abs( sbeta ) >= safmin && Math.abs( acoeff ) < small;
			lsb = abs1( salpha, 0 ) >= safmin && abs1( bcoeff, 0 ) < small;

			scale = ONE;
			if ( lsa ) {
				scale = ( small / Math.abs( sbeta ) ) * minnum( anorm, big );
			}
			if ( lsb ) {
				scale = maxnum( scale, ( small / abs1( salpha, 0 ) ) * minnum( bnorm, big ) );
			}
			if ( lsa || lsb ) {
				scale = minnum( scale, ONE / ( safmin * maxnum( maxnum( ONE, Math.abs( acoeff ) ), abs1( bcoeff, 0 ) ) ) );
				if ( lsa ) {
					acoeff = ascale * ( scale * sbeta );
				} else {
					acoeff *= scale;
				}
				if ( lsb ) {
					tr = mixed.rmulRe( scale, salpha[ 0 ], salpha[ 1 ] );
					ti = mixed.rmulIm( scale, salpha[ 0 ], salpha[ 1 ] );
					bcoeff[ 0 ] = mixed.rmulRe( bscale, tr, ti );
					bcoeff[ 1 ] = mixed.rmulIm( bscale, tr, ti );
				} else {
					tr = bcoeff[ 0 ];
					ti = bcoeff[ 1 ];
					bcoeff[ 0 ] = mixed.rmulRe( scale, tr, ti );
					bcoeff[ 1 ] = mixed.rmulIm( scale, tr, ti );
				}
			}

			acoefa = Math.abs( acoeff );
			bcoefa = abs1( bcoeff, 0 );
			xmax = ONE;

			// Initialize WORK
			for ( jr = 0; jr < N; jr++ ) {
				WORKv[ oW + (jr * sW) ] = 0.0;
				WORKv[ oW + (jr * sW) + 1 ] = 0.0;
			}
			WORKv[ oW + (je * sW) ] = 1.0;
			WORKv[ oW + (je * sW) + 1 ] = 0.0;

			dmin = maxnum( maxnum( ulp * acoefa * anorm, ulp * bcoefa * bnorm ), safmin );

			// Triangular solve: forward substitution for left eigenvectors
			for ( j = je + 1; j < N; j++ ) {
				// Scale to avoid overflow
				temp = ONE / xmax;
				if ( (acoefa * RWORK[ offsetRWork + (j * strideRWork) ]) + (bcoefa * RWORK[ offsetRWork + (( N + j ) * strideRWork) ]) > (bignum * temp) ) {
					for ( jr = je; jr < j; jr++ ) {
						wr = WORKv[ oW + (jr * sW) ];
						wi = WORKv[ oW + (jr * sW) + 1 ];
						WORKv[ oW + (jr * sW) ] = mixed.rmulRe( temp, wr, wi );
						WORKv[ oW + (jr * sW) + 1 ] = mixed.rmulIm( temp, wr, wi );
					}
					xmax = ONE;
				}

				// Compute sum
				sumaRe = 0.0;
				sumaIm = 0.0;
				sumbRe = 0.0;
				sumbIm = 0.0;

				for ( jr = je; jr < j; jr++ ) {
					// SUMA += CONJG(S(JR,J)) * WORK(JR)
					sr = Sv[ oS + (jr * sS1) + (j * sS2) ];
					si = -Sv[ oS + (jr * sS1) + (j * sS2) + 1 ]; // conjugate
					sumaRe += (sr * WORKv[ oW + (jr * sW) ]) - (si * WORKv[ oW + (jr * sW) + 1 ]);
					sumaIm += (sr * WORKv[ oW + (jr * sW) + 1 ]) + (si * WORKv[ oW + (jr * sW) ]);

					// SUMB += CONJG(P(JR,J)) * WORK(JR)
					pr = Pv[ oP + (jr * sP1) + (j * sP2) ];
					pi = -Pv[ oP + (jr * sP1) + (j * sP2) + 1 ]; // conjugate
					sumbRe += (pr * WORKv[ oW + (jr * sW) ]) - (pi * WORKv[ oW + (jr * sW) + 1 ]);
					sumbIm += (pr * WORKv[ oW + (jr * sW) + 1 ]) + (pi * WORKv[ oW + (jr * sW) ]);
				}

				// SUM = ACOEFF * SUMA - CONJG(BCOEFF) * SUMB
				sum[ 0 ] = mixed.rmulRe( acoeff, sumaRe, sumaIm ) - ( (bcoeff[ 0 ] * sumbRe) + (bcoeff[ 1 ] * sumbIm) );
				sum[ 1 ] = mixed.rmulIm( acoeff, sumaRe, sumaIm ) - ( (bcoeff[ 0 ] * sumbIm) - (bcoeff[ 1 ] * sumbRe) );

				// D = CONJG(ACOEFF * S(J,J) - BCOEFF * P(J,J))
				sjjr = Sv[ oS + (j * sS1) + (j * sS2) ];
				sjji = Sv[ oS + (j * sS1) + (j * sS2) + 1 ];
				pjjr = Pv[ oP + (j * sP1) + (j * sP2) ];
				pjji = Pv[ oP + (j * sP1) + (j * sP2) + 1 ];

				dr = mixed.rmulRe( acoeff, sjjr, sjji ) - ( (bcoeff[ 0 ] * pjjr) - (bcoeff[ 1 ] * pjji) );
				di = mixed.rmulIm( acoeff, sjjr, sjji ) - ( (bcoeff[ 0 ] * pjji) + (bcoeff[ 1 ] * pjjr) );
				d[ 0 ] = dr;
				d[ 1 ] = -di; // conjugate

				if ( abs1( d, 0 ) <= dmin ) {
					d[ 0 ] = dmin;
					d[ 1 ] = 0.0;
				}

				if ( abs1( d, 0 ) < ONE ) {
					if ( abs1( sum, 0 ) >= bignum * abs1( d, 0 ) ) {
						temp = ONE / abs1( sum, 0 );
						for ( jr = je; jr < j; jr++ ) {
							wr = WORKv[ oW + (jr * sW) ];
							wi = WORKv[ oW + (jr * sW) + 1 ];
							WORKv[ oW + (jr * sW) ] = mixed.rmulRe( temp, wr, wi );
							WORKv[ oW + (jr * sW) + 1 ] = mixed.rmulIm( temp, wr, wi );
						}
						xmax *= temp;
						tr = sum[ 0 ];
						ti = sum[ 1 ];
						sum[ 0 ] = mixed.rmulRe( temp, tr, ti );
						sum[ 1 ] = mixed.rmulIm( temp, tr, ti );
					}
				}

				// WORK(J) = ZLADIV(-SUM, D)
				ZLADIV_Xv[ 0 ] = -sum[ 0 ];
				ZLADIV_Xv[ 1 ] = -sum[ 1 ];
				ZLADIV_Yv[ 0 ] = d[ 0 ];
				ZLADIV_Yv[ 1 ] = d[ 1 ];
				zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
				WORKv[ oW + (j * sW) ] = ZLADIV_OUTv[ 0 ];
				WORKv[ oW + (j * sW) + 1 ] = ZLADIV_OUTv[ 1 ];
				xmax = maxnum( xmax, abs1( WORKv, oW + (j * sW) ) );
			}

			// Back-transform or copy result
			if ( ilback ) {
				// WORK(N+1:2N) = VL * WORK(JE:N)
				zgemv(
					'no-transpose', N, N - je, CONE, VL, strideVL1, strideVL2, offsetVL + (je * strideVL2),
					WORK, strideWork, offsetWork + (je * strideWork), CZERO, WORK, strideWork, offsetWork + (N * strideWork)
				);
				isrc = 1; // result in WORKv[N*2..]
				ibeg = 0;
			} else {
				isrc = 0; // result in WORKv[0..]
				ibeg = je;
			}

			// Normalize and store in VL
			xmax = ZERO;
			for ( jr = ibeg; jr < N; jr++ ) {
				xmax = maxnum( xmax, abs1( WORKv, oW + (( (isrc * N) + jr ) * sW) ) );
			}

			if ( xmax > safmin ) {
				temp = ONE / xmax;
				for ( jr = ibeg; jr < N; jr++ ) {
					VLv[ oVL + (jr * sVL1) + (( ieig - 1 ) * sVL2) ] = mixed.rmulRe( temp, WORKv[ oW + (( (isrc * N) + jr ) * sW) ], WORKv[ oW + (( (isrc * N) + jr ) * sW) + 1 ] );
					VLv[ oVL + (jr * sVL1) + (( ieig - 1 ) * sVL2) + 1 ] = mixed.rmulIm( temp, WORKv[ oW + (( (isrc * N) + jr ) * sW) ], WORKv[ oW + (( (isrc * N) + jr ) * sW) + 1 ] );
				}
			} else {
				ibeg = N;
			}

			for ( jr = 0; jr < ibeg; jr++ ) {
				VLv[ oVL + (jr * sVL1) + (( ieig - 1 ) * sVL2) ] = 0.0;
				VLv[ oVL + (jr * sVL1) + (( ieig - 1 ) * sVL2) + 1 ] = 0.0;
			}
		}
	}

	// ========================
	// RIGHT EIGENVECTORS
	// ========================
	if ( compr ) {
		ieig = im;

		for ( je = N - 1; je >= 0; je-- ) {
			if ( ilall ) {
				ilcomp = true;
			} else {
				ilcomp = SELECT[ offsetSELECT + (je * strideSELECT) ];
			}
			if ( !ilcomp ) {
				continue;
			}

			idx = oS + (je * sS1) + (je * sS2);
			idx2 = oP + (je * sP1) + (je * sP2);

			if ( abs1( Sv, idx ) <= safmin && Math.abs( Pv[ idx2 ] ) <= safmin ) {
				// Zero eigenvalue
				for ( jr = 0; jr < N; jr++ ) {
					VRv[ oVR + (jr * sVR1) + (( ieig - 1 ) * sVR2) ] = 0.0;
					VRv[ oVR + (jr * sVR1) + (( ieig - 1 ) * sVR2) + 1 ] = 0.0;
				}
				VRv[ oVR + (( ieig - 1 ) * sVR1) + (( ieig - 1 ) * sVR2) ] = 1.0;
				VRv[ oVR + (( ieig - 1 ) * sVR1) + (( ieig - 1 ) * sVR2) + 1 ] = 0.0;
				ieig -= 1;
				continue;
			}

			// Compute scaling
			temp = ONE / maxnum( maxnum( abs1( Sv, idx ) * ascale, Math.abs( Pv[ idx2 ] ) * bscale ), safmin );
			tr = mixed.rmulRe( temp, Sv[ idx ], Sv[ idx + 1 ] );
			ti = mixed.rmulIm( temp, Sv[ idx ], Sv[ idx + 1 ] );
			salpha[ 0 ] = mixed.rmulRe( ascale, tr, ti );
			salpha[ 1 ] = mixed.rmulIm( ascale, tr, ti );
			sbeta = ( temp * Pv[ idx2 ] ) * bscale;
			acoeff = sbeta * ascale;
			bcoeff[ 0 ] = mixed.rmulRe( bscale, salpha[ 0 ], salpha[ 1 ] );
			bcoeff[ 1 ] = mixed.rmulIm( bscale, salpha[ 0 ], salpha[ 1 ] );

			lsa = Math.abs( sbeta ) >= safmin && Math.abs( acoeff ) < small;
			lsb = abs1( salpha, 0 ) >= safmin && abs1( bcoeff, 0 ) < small;

			scale = ONE;
			if ( lsa ) {
				scale = ( small / Math.abs( sbeta ) ) * minnum( anorm, big );
			}
			if ( lsb ) {
				scale = maxnum( scale, ( small / abs1( salpha, 0 ) ) * minnum( bnorm, big ) );
			}
			if ( lsa || lsb ) {
				scale = minnum( scale, ONE / ( safmin * maxnum( maxnum( ONE, Math.abs( acoeff ) ), abs1( bcoeff, 0 ) ) ) );
				if ( lsa ) {
					acoeff = ascale * ( scale * sbeta );
				} else {
					acoeff *= scale;
				}
				if ( lsb ) {
					tr = mixed.rmulRe( scale, salpha[ 0 ], salpha[ 1 ] );
					ti = mixed.rmulIm( scale, salpha[ 0 ], salpha[ 1 ] );
					bcoeff[ 0 ] = mixed.rmulRe( bscale, tr, ti );
					bcoeff[ 1 ] = mixed.rmulIm( bscale, tr, ti );
				} else {
					tr = bcoeff[ 0 ];
					ti = bcoeff[ 1 ];
					bcoeff[ 0 ] = mixed.rmulRe( scale, tr, ti );
					bcoeff[ 1 ] = mixed.rmulIm( scale, tr, ti );
				}
			}

			acoefa = Math.abs( acoeff );
			bcoefa = abs1( bcoeff, 0 );
			xmax = ONE;

			// Initialize WORK
			for ( jr = 0; jr < N; jr++ ) {
				WORKv[ oW + (jr * sW) ] = 0.0;
				WORKv[ oW + (jr * sW) + 1 ] = 0.0;
			}
			WORKv[ oW + (je * sW) ] = 1.0;
			WORKv[ oW + (je * sW) + 1 ] = 0.0;

			dmin = maxnum( maxnum( ulp * acoefa * anorm, ulp * bcoefa * bnorm ), safmin );

			// Initialize WORK(1:JE-1) = ACOEFF * S(:,JE) - BCOEFF * P(:,JE)
			for ( jr = 0; jr < je; jr++ ) {
				srr = Sv[ oS + (jr * sS1) + (je * sS2) ];
				sri = Sv[ oS + (jr * sS1) + (je * sS2) + 1 ];
				prr = Pv[ oP + (jr * sP1) + (je * sP2) ];
				pri = Pv[ oP + (jr * sP1) + (je * sP2) + 1 ];
				WORKv[ oW + (jr * sW) ] = mixed.rmulRe( acoeff, srr, sri ) - ( (bcoeff[ 0 ] * prr) - (bcoeff[ 1 ] * pri) );
				WORKv[ oW + (jr * sW) + 1 ] = mixed.rmulIm( acoeff, srr, sri ) - ( (bcoeff[ 0 ] * pri) + (bcoeff[ 1 ] * prr) );
			}

			// Back-substitution
			for ( j = je - 1; j >= 0; j-- ) {
				// D = ACOEFF * S(J,J) - BCOEFF * P(J,J)
				sjjr = Sv[ oS + (j * sS1) + (j * sS2) ];
				sjji = Sv[ oS + (j * sS1) + (j * sS2) + 1 ];
				pjjr = Pv[ oP + (j * sP1) + (j * sP2) ];
				pjji = Pv[ oP + (j * sP1) + (j * sP2) + 1 ];

				d[ 0 ] = mixed.rmulRe( acoeff, sjjr, sjji ) - ( (bcoeff[ 0 ] * pjjr) - (bcoeff[ 1 ] * pjji) );
				d[ 1 ] = mixed.rmulIm( acoeff, sjjr, sjji ) - ( (bcoeff[ 0 ] * pjji) + (bcoeff[ 1 ] * pjjr) );

				if ( abs1( d, 0 ) <= dmin ) {
					d[ 0 ] = dmin;
					d[ 1 ] = 0.0;
				}

				if ( abs1( d, 0 ) < ONE ) {
					if ( abs1( WORKv, oW + (j * sW) ) >= bignum * abs1( d, 0 ) ) {
						temp = ONE / abs1( WORKv, oW + (j * sW) );
						for ( jr = 0; jr <= je; jr++ ) {
							wr = WORKv[ oW + (jr * sW) ];
							wi = WORKv[ oW + (jr * sW) + 1 ];
							WORKv[ oW + (jr * sW) ] = mixed.rmulRe( temp, wr, wi );
							WORKv[ oW + (jr * sW) + 1 ] = mixed.rmulIm( temp, wr, wi );
						}
					}
				}

				// WORK(J) = ZLADIV(-WORK(J), D)
				ZLADIV_Xv[ 0 ] = -WORKv[ oW + (j * sW) ];
				ZLADIV_Xv[ 1 ] = -WORKv[ oW + (j * sW) + 1 ];
				ZLADIV_Yv[ 0 ] = d[ 0 ];
				ZLADIV_Yv[ 1 ] = d[ 1 ];
				zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
				WORKv[ oW + (j * sW) ] = ZLADIV_OUTv[ 0 ];
				WORKv[ oW + (j * sW) + 1 ] = ZLADIV_OUTv[ 1 ];

				if ( j > 0 ) {
					// Scale to avoid overflow and update
					if ( abs1( WORKv, oW + (j * sW) ) > ONE ) {
						temp = ONE / abs1( WORKv, oW + (j * sW) );
						if ( (acoefa * RWORK[ offsetRWork + (j * strideRWork) ]) + (bcoefa * RWORK[ offsetRWork + (( N + j ) * strideRWork) ]) >= (bignum * temp) ) {
							for ( jr = 0; jr <= je; jr++ ) {
								wr = WORKv[ oW + (jr * sW) ];
								wi = WORKv[ oW + (jr * sW) + 1 ];
								WORKv[ oW + (jr * sW) ] = mixed.rmulRe( temp, wr, wi );
								WORKv[ oW + (jr * sW) + 1 ] = mixed.rmulIm( temp, wr, wi );
							}
						}
					}

					// CA = ACOEFF * WORK(J)
					ca[ 0 ] = mixed.rmulRe( acoeff, WORKv[ oW + (j * sW) ], WORKv[ oW + (j * sW) + 1 ] );
					ca[ 1 ] = mixed.rmulIm( acoeff, WORKv[ oW + (j * sW) ], WORKv[ oW + (j * sW) + 1 ] );

					// CB = BCOEFF * WORK(J)
					cb[ 0 ] = (bcoeff[ 0 ] * WORKv[ oW + (j * sW) ]) - (bcoeff[ 1 ] * WORKv[ oW + (j * sW) + 1 ]);
					cb[ 1 ] = (bcoeff[ 0 ] * WORKv[ oW + (j * sW) + 1 ]) + (bcoeff[ 1 ] * WORKv[ oW + (j * sW) ]);

					for ( jr = 0; jr < j; jr++ ) {
						// WORK(JR) = ( WORK(JR) + CA*S(JR,J) ) - CB*P(JR,J), in the Fortran order
						sr = Sv[ oS + (jr * sS1) + (j * sS2) ];
						si = Sv[ oS + (jr * sS1) + (j * sS2) + 1 ];
						pr = Pv[ oP + (jr * sP1) + (j * sP2) ];
						pi = Pv[ oP + (jr * sP1) + (j * sP2) + 1 ];

						WORKv[ oW + (jr * sW) ] = ( WORKv[ oW + (jr * sW) ] + ( (ca[ 0 ] * sr) - (ca[ 1 ] * si) ) ) - ( (cb[ 0 ] * pr) - (cb[ 1 ] * pi) );
						WORKv[ oW + (jr * sW) + 1 ] = ( WORKv[ oW + (jr * sW) + 1 ] + ( (ca[ 0 ] * si) + (ca[ 1 ] * sr) ) ) - ( (cb[ 0 ] * pi) + (cb[ 1 ] * pr) );
					}
				}
			}

			// Back-transform or copy result
			if ( ilback ) {
				zgemv(
					'no-transpose', N, je + 1, CONE, VR, strideVR1, strideVR2, offsetVR,
					WORK, strideWork, offsetWork, CZERO, WORK, strideWork, offsetWork + (N * strideWork)
				);
				isrc = 1;
				iend = N;
			} else {
				isrc = 0;
				iend = je + 1;
			}

			// Normalize and store in VR
			xmax = ZERO;
			for ( jr = 0; jr < iend; jr++ ) {
				xmax = maxnum( xmax, abs1( WORKv, oW + (( (isrc * N) + jr ) * sW) ) );
			}

			if ( xmax > safmin ) {
				temp = ONE / xmax;
				for ( jr = 0; jr < iend; jr++ ) {
					VRv[ oVR + (jr * sVR1) + (( ieig - 1 ) * sVR2) ] = mixed.rmulRe( temp, WORKv[ oW + (( (isrc * N) + jr ) * sW) ], WORKv[ oW + (( (isrc * N) + jr ) * sW) + 1 ] );
					VRv[ oVR + (jr * sVR1) + (( ieig - 1 ) * sVR2) + 1 ] = mixed.rmulIm( temp, WORKv[ oW + (( (isrc * N) + jr ) * sW) ], WORKv[ oW + (( (isrc * N) + jr ) * sW) + 1 ] );
				}
			} else {
				iend = 0;
			}

			for ( jr = iend; jr < N; jr++ ) {
				VRv[ oVR + (jr * sVR1) + (( ieig - 1 ) * sVR2) ] = 0.0;
				VRv[ oVR + (jr * sVR1) + (( ieig - 1 ) * sVR2) + 1 ] = 0.0;
			}

			ieig -= 1;
		}
	}

	return 0;
}


// EXPORTS //

export default ztgevc;
