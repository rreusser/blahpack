/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, no-mixed-operators */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dgemv from '../../../blas/dgemv/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlag2 from '../../dlag2/lib/base.js';
import dlaln2 from '../../dlaln2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const SAFETY = 100.0;

// Machine constants (hoisted to module scope)
const SAFMIN = dlamch( 'safe-minimum' );
const ULP = dlamch( 'epsilon' ) * dlamch( 'base' );

// Scratch arrays for dlaln2 output X (2x2)
const XOUT = new Float64Array( 4 );

// Scratch arrays for dlag2 calls (2x2 submatrices)
const ABLOCK = new Float64Array( 4 );
const BBLOCK = new Float64Array( 4 );

// Scratch arrays for SUM, SUMS, SUMP (2x2 each, column-major)
const SUM = new Float64Array( 4 );
const SUMS = new Float64Array( 4 );
const SUMP = new Float64Array( 4 );
const BDIAG = new Float64Array( 2 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const XNORM = new Float64Array( 1 );
const SCALE1 = new Float64Array( 1 );
const SCALE2 = new Float64Array( 1 );
const WR1 = new Float64Array( 1 );
const WR2 = new Float64Array( 1 );
const WI = new Float64Array( 1 );


// MAIN //

/**
* Computes some or all of the right and/or left generalized eigenvectors of
* a pair of real upper quasi-triangular matrices (S,P).
*
* Matrix S must be in quasi-triangular form. Matrix P must be upper triangular.
*
* @private
* @param {('left'|'right'|'both')} side - specifies whether right ('right'), left ('left'), or both ('both') eigenvectors are computed
* @param {('all'|'backtransform'|'selected')} howmny - specifies which eigenvectors: 'all', 'selected', or 'backtransform'
* @param {Uint8Array} SELECT - selection array for eigenvectors (used when howmny='selected')
* @param {integer} strideSELECT - stride length for `SELECT`
* @param {NonNegativeInteger} offsetSELECT - starting index for `SELECT`
* @param {NonNegativeInteger} N - order of the matrices S and P
* @param {Float64Array} S - upper quasi-triangular matrix S
* @param {integer} strideS1 - stride of the first dimension of `S`
* @param {integer} strideS2 - stride of the second dimension of `S`
* @param {NonNegativeInteger} offsetS - starting index for `S`
* @param {Float64Array} P - upper triangular matrix P
* @param {integer} strideP1 - stride of the first dimension of `P`
* @param {integer} strideP2 - stride of the second dimension of `P`
* @param {NonNegativeInteger} offsetP - starting index for `P`
* @param {Float64Array} VL - left eigenvector matrix (input/output)
* @param {integer} strideVL1 - stride of the first dimension of `VL`
* @param {integer} strideVL2 - stride of the second dimension of `VL`
* @param {NonNegativeInteger} offsetVL - starting index for `VL`
* @param {Float64Array} VR - right eigenvector matrix (input/output)
* @param {integer} strideVR1 - stride of the first dimension of `VR`
* @param {integer} strideVR2 - stride of the second dimension of `VR`
* @param {NonNegativeInteger} offsetVR - starting index for `VR`
* @param {NonNegativeInteger} mm - number of columns available in VL and/or VR
* @param {Int32Array} M - output (length-1 array): the number of columns in the arrays VL and/or VR actually used to store the eigenvectors
* @param {Float64Array} WORK - workspace array of length >= 6*N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {integer} status code (0 = success)
*/
function dtgevc( side, howmny, SELECT, strideSELECT, offsetSELECT, N, S, strideS1, strideS2, offsetS, P, strideP1, strideP2, offsetP, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, mm, M, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	const scaleOut = SCALE_OUT;
	const xnorm = XNORM;
	const scale1 = SCALE1;
	const scale2 = SCALE2;
	scale2[ 0 ] = 0.0;
	const wr1 = WR1;
	const wr2 = WR2;
	const wi = WI;
	let ilcplx, ilcomp, ilback, ilabad, ilbbad, bcoefa, bcoefi, bcoefr, acoefa;
	let creala, crealb, cimaga, cimagb, temp2r, temp2i, salfar, xscale, il2by2;
	let cre2a, cre2b, cim2a, cim2b, compl, compr, ilall, sbeta, acoef, anorm;
	let bnorm, scale, temp2, dmin, xmax, temp, ieig, ibeg, iend, lsa, lsb;
	let nw, na, im, je, jr, jw, ja, jc, j, i;

	// Decode SIDE
	if ( side === 'right' ) {
		compl = false;
		compr = true;
	} else if ( side === 'left' ) {
		compl = true;
		compr = false;
	} else {
		compl = true;
		compr = true;
	}

	// Decode HOWMNY
	if ( howmny === 'all' ) {
		ilall = true;
		ilback = false;
	} else if ( howmny === 'selected' ) {
		ilall = false;
		ilback = false;
	} else {
		// 'backtransform'
		ilall = true;
		ilback = true;
	}

	// Count eigenvectors if not computing all
	if ( ilall ) {
		im = N;
	} else {
		im = 0;
		ilcplx = false;
		for ( j = 0; j < N; j++ ) {
			if ( ilcplx ) {
				ilcplx = false;
				continue;
			}
			if ( j < N - 1 ) {
				if ( S[ offsetS + (j+1)*strideS1 + j*strideS2 ] !== ZERO ) {
					ilcplx = true;
				}
			}
			if ( ilcplx ) {
				if ( SELECT[ offsetSELECT + j*strideSELECT ] !== 0.0 || SELECT[ offsetSELECT + (j+1)*strideSELECT ] !== 0.0 ) {
					im += 2;
				}
			} else if ( SELECT[ offsetSELECT + j*strideSELECT ] !== 0.0 ) {
				im += 1;
			}
		}
	}

	// Check for validity of S (quasi-triangular) and P (upper triangular)
	ilabad = false;
	ilbbad = false;
	for ( j = 0; j < N - 1; j++ ) {
		if ( S[ offsetS + (j+1)*strideS1 + j*strideS2 ] !== ZERO ) {
			if ( P[ offsetP + j*strideP1 + j*strideP2 ] === ZERO ||
				P[ offsetP + (j+1)*strideP1 + (j+1)*strideP2 ] === ZERO ||
				P[ offsetP + j*strideP1 + (j+1)*strideP2 ] !== ZERO ) {
				ilbbad = true;
			}
			if ( j < N - 2 ) {
				if ( S[ offsetS + (j+2)*strideS1 + (j+1)*strideS2 ] !== ZERO ) {
					ilabad = true;
				}
			}
		}
	}

	if ( ilabad ) {
		return -5;
	}
	if ( ilbbad ) {
		return -7;
	}
	if ( mm < im ) {
		return -13;
	}
	M[ 0 ] = im;

	// Quick return if possible
	if ( N === 0 ) {
		return 0;
	}

	// Machine constants
	const small = SAFMIN * N / ULP;
	const big = ONE / small;
	const bignum = ONE / ( SAFMIN * N );

	// Compute column norms of S and P (for scaling)
	anorm = Math.abs( S[ offsetS ] );
	if ( N > 1 ) {
		anorm += Math.abs( S[ offsetS + strideS1 ] );
	}
	bnorm = Math.abs( P[ offsetP ] );
	WORK[ offsetWork ] = ZERO;
	WORK[ offsetWork + N * strideWork ] = ZERO;

	for ( j = 1; j < N; j++ ) {
		temp = ZERO;
		temp2 = ZERO;
		if ( S[ offsetS + j*strideS1 + (j-1)*strideS2 ] === ZERO ) {
			iend = j - 1;
		} else {
			iend = j - 2;
		}
		for ( i = 0; i <= iend; i++ ) {
			temp += Math.abs( S[ offsetS + i*strideS1 + j*strideS2 ] );
			temp2 += Math.abs( P[ offsetP + i*strideP1 + j*strideP2 ] );
		}
		WORK[ offsetWork + j*strideWork ] = temp;
		WORK[ offsetWork + (N+j)*strideWork ] = temp2;
		for ( i = iend + 1; i <= Math.min( j + 1, N - 1 ); i++ ) {
			temp += Math.abs( S[ offsetS + i*strideS1 + j*strideS2 ] );
			temp2 += Math.abs( P[ offsetP + i*strideP1 + j*strideP2 ] );
		}
		anorm = maxnum( anorm, temp );
		bnorm = maxnum( bnorm, temp2 );
	}

	const ascale = ONE / maxnum( anorm, SAFMIN );
	const bscale = ONE / maxnum( bnorm, SAFMIN );

	// =============================================

	// Left eigenvectors

	// =============================================
	if ( compl ) {
		ieig = 0;
		ilcplx = false;

		for ( je = 0; je < N; je++ ) {
			// Skip second of a complex pair
			if ( ilcplx ) {
				ilcplx = false;
				continue;
			}
			nw = 1;
			if ( je < N - 1 ) {
				if ( S[ offsetS + (je+1)*strideS1 + je*strideS2 ] !== ZERO ) {
					ilcplx = true;
					nw = 2;
				}
			}
			if ( ilall ) {
				ilcomp = true;
			} else if ( ilcplx ) {
				ilcomp = ( SELECT[ offsetSELECT + je*strideSELECT ] !== 0.0 || SELECT[ offsetSELECT + (je+1)*strideSELECT ] !== 0.0 );
			} else {
				ilcomp = ( SELECT[ offsetSELECT + je*strideSELECT ] !== 0.0 );
			}
			if ( !ilcomp ) {
				continue;
			}

			// Handle degenerate case: both S(je,je) and P(je,je) small
			if ( !ilcplx ) {
				if ( Math.abs( S[ offsetS + je*strideS1 + je*strideS2 ] ) <= SAFMIN &&
					Math.abs( P[ offsetP + je*strideP1 + je*strideP2 ] ) <= SAFMIN ) {
					// Set unit eigenvector
					for ( jr = 0; jr < N; jr++ ) {
						VL[ offsetVL + jr*strideVL1 + ieig*strideVL2 ] = ZERO;
					}
					VL[ offsetVL + ieig*strideVL1 + ieig*strideVL2 ] = ONE;
					ieig += 1;
					continue;
				}
			}

			// Clear work vectors
			for ( jr = 0; jr < nw * N; jr++ ) {
				WORK[ offsetWork + (2*N + jr)*strideWork ] = ZERO;
			}

			if ( ilcplx ) {
				// Complex eigenvalue pair - use dlag2
				// Copy 2x2 block of S into scratch
				ABLOCK[ 0 ] = S[ offsetS + je*strideS1 + je*strideS2 ];
				ABLOCK[ 1 ] = S[ offsetS + (je+1)*strideS1 + je*strideS2 ];
				ABLOCK[ 2 ] = S[ offsetS + je*strideS1 + (je+1)*strideS2 ];
				ABLOCK[ 3 ] = S[ offsetS + (je+1)*strideS1 + (je+1)*strideS2 ];

				BBLOCK[ 0 ] = P[ offsetP + je*strideP1 + je*strideP2 ];
				BBLOCK[ 1 ] = P[ offsetP + (je+1)*strideP1 + je*strideP2 ];
				BBLOCK[ 2 ] = P[ offsetP + je*strideP1 + (je+1)*strideP2 ];
				BBLOCK[ 3 ] = P[ offsetP + (je+1)*strideP1 + (je+1)*strideP2 ];

				dlag2( ABLOCK, 1, 2, 0, BBLOCK, 1, 2, 0, SAFMIN * SAFETY, scale1, scale2, wr1, wr2, wi );
				acoef = scale1[ 0 ];
				bcoefr = wr1[ 0 ];
				bcoefi = -wi[ 0 ];

				if ( bcoefi === ZERO ) {
					return je + 1; // INFO = JE (1-based)
				}

				// Scale coefficients
				acoefa = Math.abs( acoef );
				bcoefa = Math.abs( bcoefr ) + Math.abs( bcoefi );
				scale = ONE;
				if ( acoefa * ULP < SAFMIN && acoefa >= SAFMIN ) {
					scale = ( SAFMIN / ULP ) / acoefa;
				}
				if ( bcoefa * ULP < SAFMIN && bcoefa >= SAFMIN ) {
					scale = maxnum( scale, ( SAFMIN / ULP ) / bcoefa );
				}
				if ( SAFMIN * acoefa > ascale ) {
					scale = ascale / ( SAFMIN * acoefa );
				}
				if ( SAFMIN * bcoefa > bscale ) {
					scale = minnum( scale, bscale / ( SAFMIN * bcoefa ) );
				}
				if ( scale !== ONE ) {
					acoef = scale * acoef;
					acoefa = Math.abs( acoef );
					bcoefr = scale * bcoefr;
					bcoefi = scale * bcoefi;
					bcoefa = Math.abs( bcoefr ) + Math.abs( bcoefi );
				}

				// Compute initial vector for complex pair
				temp = acoef * S[ offsetS + (je+1)*strideS1 + je*strideS2 ];
				temp2r = acoef * S[ offsetS + je*strideS1 + je*strideS2 ] - bcoefr * P[ offsetP + je*strideP1 + je*strideP2 ];
				temp2i = -bcoefi * P[ offsetP + je*strideP1 + je*strideP2 ];
				if ( Math.abs( temp ) > Math.abs( temp2r ) + Math.abs( temp2i ) ) {
					WORK[ offsetWork + (2*N + je)*strideWork ] = ONE;
					WORK[ offsetWork + (3*N + je)*strideWork ] = ZERO;
					WORK[ offsetWork + (2*N + je + 1)*strideWork ] = -temp2r / temp;
					WORK[ offsetWork + (3*N + je + 1)*strideWork ] = -temp2i / temp;
				} else {
					WORK[ offsetWork + (2*N + je + 1)*strideWork ] = ONE;
					WORK[ offsetWork + (3*N + je + 1)*strideWork ] = ZERO;
					temp = acoef * S[ offsetS + je*strideS1 + (je+1)*strideS2 ];
					WORK[ offsetWork + (2*N + je)*strideWork ] = ( bcoefr * P[ offsetP + (je+1)*strideP1 + (je+1)*strideP2 ] - acoef * S[ offsetS + (je+1)*strideS1 + (je+1)*strideS2 ] ) / temp;
					WORK[ offsetWork + (3*N + je)*strideWork ] = bcoefi * P[ offsetP + (je+1)*strideP1 + (je+1)*strideP2 ] / temp;
				}
				xmax = maxnum(Math.abs( WORK[ offsetWork + (2*N + je)*strideWork ] ) + Math.abs( WORK[ offsetWork + (3*N + je)*strideWork ] ), Math.abs( WORK[ offsetWork + (2*N + je + 1)*strideWork ] ) + Math.abs( WORK[ offsetWork + (3*N + je + 1)*strideWork ] ));
			} else {
				// Real eigenvalue - compute coefficients
				temp = ONE / maxnum( maxnum( Math.abs( S[ offsetS + je*strideS1 + je*strideS2 ] ) * ascale, Math.abs( P[ offsetP + je*strideP1 + je*strideP2 ] ) * bscale ), SAFMIN );
				salfar = ( temp * S[ offsetS + je*strideS1 + je*strideS2 ] ) * ascale;
				sbeta = ( temp * P[ offsetP + je*strideP1 + je*strideP2 ] ) * bscale;
				acoef = sbeta * ascale;
				bcoefr = salfar * bscale;
				bcoefi = ZERO;

				// Scale to avoid underflow
				scale = ONE;
				lsa = ( Math.abs( sbeta ) >= SAFMIN && Math.abs( acoef ) < small );
				lsb = ( Math.abs( salfar ) >= SAFMIN && Math.abs( bcoefr ) < small );
				if ( lsa ) {
					scale = ( small / Math.abs( sbeta ) ) * minnum( anorm, big );
				}
				if ( lsb ) {
					scale = maxnum( scale, ( small / Math.abs( salfar ) ) * minnum( bnorm, big ) );
				}
				if ( lsa || lsb ) {
					scale = minnum( scale, ONE / ( SAFMIN * maxnum( maxnum( ONE, Math.abs( acoef ) ), Math.abs( bcoefr ) ) ) );
					if ( lsa ) {
						acoef = ascale * ( scale * sbeta );
					} else {
						acoef = scale * acoef;
					}
					if ( lsb ) {
						bcoefr = bscale * ( scale * salfar );
					} else {
						bcoefr = scale * bcoefr;
					}
				}
				acoefa = Math.abs( acoef );
				bcoefa = Math.abs( bcoefr );

				// Set initial vector
				WORK[ offsetWork + (2*N + je)*strideWork ] = ONE;
				xmax = ONE;
			}

			dmin = maxnum( maxnum( ULP * acoefa * anorm, ULP * bcoefa * bnorm ), SAFMIN );

			// Triangular solve - forward substitution for left eigenvectors
			il2by2 = false;
			for ( j = je + nw; j < N; j++ ) {
				if ( il2by2 ) {
					il2by2 = false;
					continue;
				}

				na = 1;
				BDIAG[ 0 ] = P[ offsetP + j*strideP1 + j*strideP2 ];
				if ( j < N - 1 ) {
					if ( S[ offsetS + (j+1)*strideS1 + j*strideS2 ] !== ZERO ) {
						il2by2 = true;
						BDIAG[ 1 ] = P[ offsetP + (j+1)*strideP1 + (j+1)*strideP2 ];
						na = 2;
					}
				}

				// Check for scaling
				xscale = ONE / maxnum( ONE, xmax );
				temp = maxnum( maxnum( WORK[ offsetWork + j*strideWork ], WORK[ offsetWork + (N+j)*strideWork ] ), acoefa * WORK[ offsetWork + j*strideWork ] + bcoefa * WORK[ offsetWork + (N+j)*strideWork ] );
				if ( il2by2 ) {
					temp = maxnum( maxnum( maxnum( temp, WORK[ offsetWork + (j+1)*strideWork ] ), WORK[ offsetWork + (N+j+1)*strideWork ] ), acoefa * WORK[ offsetWork + (j+1)*strideWork ] + bcoefa * WORK[ offsetWork + (N+j+1)*strideWork ] );
				}
				if ( temp > bignum * xscale ) {
					for ( jw = 0; jw < nw; jw++ ) {
						for ( jr = je; jr < j; jr++ ) {
							WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ] = xscale * WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
						}
					}
					xmax *= xscale;
				}

				// Compute SUMS and SUMP
				for ( jw = 0; jw < nw; jw++ ) {
					for ( ja = 0; ja < na; ja++ ) {
						SUMS[ ja + jw * 2 ] = ZERO;
						SUMP[ ja + jw * 2 ] = ZERO;
						for ( jr = je; jr < j; jr++ ) {
							SUMS[ ja + jw * 2 ] += S[ offsetS + jr*strideS1 + (j+ja)*strideS2 ] * WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
							SUMP[ ja + jw * 2 ] += P[ offsetP + jr*strideP1 + (j+ja)*strideP2 ] * WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
						}
					}
				}

				// Compute SUM
				for ( ja = 0; ja < na; ja++ ) {
					if ( ilcplx ) {
						SUM[ ja ] = -acoef * SUMS[ ja ] + bcoefr * SUMP[ ja ] - bcoefi * SUMP[ ja + 2 ];
						SUM[ ja + 2 ] = -acoef * SUMS[ ja + 2 ] + bcoefr * SUMP[ ja + 2 ] + bcoefi * SUMP[ ja ];
					} else {
						SUM[ ja ] = -acoef * SUMS[ ja ] + bcoefr * SUMP[ ja ];
					}
				}

				// Solve via dlaln2
				dlaln2( true, na, nw, dmin, acoef, S, strideS1, strideS2, offsetS + j*strideS1 + j*strideS2, BDIAG[ 0 ], BDIAG[ 1 ], SUM, 1, 2, 0, bcoefr, bcoefi, XOUT, 1, 2, 0, scaleOut, xnorm );
				scale = scaleOut[ 0 ];
				temp = xnorm[ 0 ];

				if ( scale < ONE ) {
					for ( jw = 0; jw < nw; jw++ ) {
						for ( jr = je; jr < j; jr++ ) {
							WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ] = scale * WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
						}
					}
					xmax = scale * xmax;
				}

				// Copy solution back to WORK
				for ( jw = 0; jw < nw; jw++ ) {
					for ( ja = 0; ja < na; ja++ ) {
						WORK[ offsetWork + ((jw+2)*N + j + ja)*strideWork ] = XOUT[ ja + jw * 2 ];
					}
				}
				xmax = maxnum( xmax, temp );
			}

			// Back-transform or copy eigenvectors
			ieig += 1;
			if ( ilback ) {
				for ( jw = 0; jw < nw; jw++ ) {
					dgemv( 'no-transpose', N, N - je, ONE, VL, strideVL1, strideVL2, offsetVL + je*strideVL2, WORK, strideWork, offsetWork + ((jw+2)*N + je)*strideWork, ZERO, WORK, strideWork, offsetWork + ((jw+4)*N)*strideWork);
				}
				dlacpy( 'all', N, nw, WORK, strideWork, N * strideWork, offsetWork + 4*N*strideWork, VL, strideVL1, strideVL2, offsetVL + je*strideVL2);
				ibeg = 0;
			} else {
				dlacpy( 'all', N, nw, WORK, strideWork, N * strideWork, offsetWork + 2*N*strideWork, VL, strideVL1, strideVL2, offsetVL + (ieig - 1)*strideVL2);
				ibeg = je;
			}

			// Normalize eigenvectors
			xmax = ZERO;
			if ( ilcplx ) {
				for ( j = ibeg; j < N; j++ ) {
					xmax = maxnum( xmax, Math.abs( VL[ offsetVL + j*strideVL1 + (ieig-1)*strideVL2 ] ) +
						Math.abs( VL[ offsetVL + j*strideVL1 + ieig*strideVL2 ] ));
				}
			} else {
				for ( j = ibeg; j < N; j++ ) {
					xmax = maxnum( xmax, Math.abs( VL[ offsetVL + j*strideVL1 + (ieig-1)*strideVL2 ] ) );
				}
			}

			if ( xmax > SAFMIN ) {
				xscale = ONE / xmax;
				for ( jw = 0; jw < nw; jw++ ) {
					for ( jr = ibeg; jr < N; jr++ ) {
						VL[ offsetVL + jr*strideVL1 + (ieig - 1 + jw)*strideVL2 ] = xscale * VL[ offsetVL + jr*strideVL1 + (ieig - 1 + jw)*strideVL2 ];
					}
				}
			}
			ieig += nw - 1;
		}
	}

	// =============================================
	// Right eigenvectors
	// =============================================
	if ( compr ) {
		ieig = im;
		ilcplx = false;

		for ( je = N - 1; je >= 0; je-- ) {
			// Skip second of a complex pair
			if ( ilcplx ) {
				ilcplx = false;
				continue;
			}
			nw = 1;
			if ( je > 0 ) {
				if ( S[ offsetS + je*strideS1 + (je-1)*strideS2 ] !== ZERO ) {
					ilcplx = true;
					nw = 2;
				}
			}
			if ( ilall ) {
				ilcomp = true;
			} else if ( ilcplx ) {
				ilcomp = ( SELECT[ offsetSELECT + je*strideSELECT ] !== 0.0 || SELECT[ offsetSELECT + (je-1)*strideSELECT ] !== 0.0 );
			} else {
				ilcomp = ( SELECT[ offsetSELECT + je*strideSELECT ] !== 0.0 );
			}
			if ( !ilcomp ) {
				continue;
			}

			// Handle degenerate case
			if ( !ilcplx ) {
				if ( Math.abs( S[ offsetS + je*strideS1 + je*strideS2 ] ) <= SAFMIN &&
					Math.abs( P[ offsetP + je*strideP1 + je*strideP2 ] ) <= SAFMIN ) {
					ieig -= 1;
					for ( jr = 0; jr < N; jr++ ) {
						VR[ offsetVR + jr*strideVR1 + ieig*strideVR2 ] = ZERO;
					}
					VR[ offsetVR + ieig*strideVR1 + ieig*strideVR2 ] = ONE;
					continue;
				}
			}

			// Clear work vectors
			for ( jw = 0; jw < nw; jw++ ) {
				for ( jr = 0; jr < N; jr++ ) {
					WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ] = ZERO;
				}
			}

			if ( ilcplx ) {
				// Complex eigenvalue pair - use dlag2
				ABLOCK[ 0 ] = S[ offsetS + (je-1)*strideS1 + (je-1)*strideS2 ];
				ABLOCK[ 1 ] = S[ offsetS + je*strideS1 + (je-1)*strideS2 ];
				ABLOCK[ 2 ] = S[ offsetS + (je-1)*strideS1 + je*strideS2 ];
				ABLOCK[ 3 ] = S[ offsetS + je*strideS1 + je*strideS2 ];

				BBLOCK[ 0 ] = P[ offsetP + (je-1)*strideP1 + (je-1)*strideP2 ];
				BBLOCK[ 1 ] = P[ offsetP + je*strideP1 + (je-1)*strideP2 ];
				BBLOCK[ 2 ] = P[ offsetP + (je-1)*strideP1 + je*strideP2 ];
				BBLOCK[ 3 ] = P[ offsetP + je*strideP1 + je*strideP2 ];

				dlag2( ABLOCK, 1, 2, 0, BBLOCK, 1, 2, 0, SAFMIN * SAFETY, scale1, scale2, wr1, wr2, wi );
				acoef = scale1[ 0 ];
				bcoefr = wr1[ 0 ];
				bcoefi = wi[ 0 ];

				if ( bcoefi === ZERO ) {
					return je; // INFO = JE-1 (0-based) -> je in Fortran is je-1+1
				}

				// Scale coefficients
				acoefa = Math.abs( acoef );
				bcoefa = Math.abs( bcoefr ) + Math.abs( bcoefi );
				scale = ONE;
				if ( acoefa * ULP < SAFMIN && acoefa >= SAFMIN ) {
					scale = ( SAFMIN / ULP ) / acoefa;
				}
				if ( bcoefa * ULP < SAFMIN && bcoefa >= SAFMIN ) {
					scale = maxnum( scale, ( SAFMIN / ULP ) / bcoefa );
				}
				if ( SAFMIN * acoefa > ascale ) {
					scale = ascale / ( SAFMIN * acoefa );
				}
				if ( SAFMIN * bcoefa > bscale ) {
					scale = minnum( scale, bscale / ( SAFMIN * bcoefa ) );
				}
				if ( scale !== ONE ) {
					acoef = scale * acoef;
					acoefa = Math.abs( acoef );
					bcoefr = scale * bcoefr;
					bcoefi = scale * bcoefi;
					bcoefa = Math.abs( bcoefr ) + Math.abs( bcoefi );
				}

				// Compute initial vector for complex pair
				temp = acoef * S[ offsetS + je*strideS1 + (je-1)*strideS2 ];
				temp2r = acoef * S[ offsetS + je*strideS1 + je*strideS2 ] - bcoefr * P[ offsetP + je*strideP1 + je*strideP2 ];
				temp2i = -bcoefi * P[ offsetP + je*strideP1 + je*strideP2 ];
				if ( Math.abs( temp ) >= Math.abs( temp2r ) + Math.abs( temp2i ) ) {
					WORK[ offsetWork + (2*N + je)*strideWork ] = ONE;
					WORK[ offsetWork + (3*N + je)*strideWork ] = ZERO;
					WORK[ offsetWork + (2*N + je - 1)*strideWork ] = -temp2r / temp;
					WORK[ offsetWork + (3*N + je - 1)*strideWork ] = -temp2i / temp;
				} else {
					WORK[ offsetWork + (2*N + je - 1)*strideWork ] = ONE;
					WORK[ offsetWork + (3*N + je - 1)*strideWork ] = ZERO;
					temp = acoef * S[ offsetS + (je-1)*strideS1 + je*strideS2 ];
					WORK[ offsetWork + (2*N + je)*strideWork ] = ( bcoefr * P[ offsetP + (je-1)*strideP1 + (je-1)*strideP2 ] - acoef * S[ offsetS + (je-1)*strideS1 + (je-1)*strideS2 ] ) / temp;
					WORK[ offsetWork + (3*N + je)*strideWork ] = bcoefi * P[ offsetP + (je-1)*strideP1 + (je-1)*strideP2 ] / temp;
				}

				xmax = maxnum(Math.abs( WORK[ offsetWork + (2*N + je)*strideWork ] ) + Math.abs( WORK[ offsetWork + (3*N + je)*strideWork ] ), Math.abs( WORK[ offsetWork + (2*N + je - 1)*strideWork ] ) + Math.abs( WORK[ offsetWork + (3*N + je - 1)*strideWork ] ));

				// Compute initial RHS
				creala = acoef * WORK[ offsetWork + (2*N + je - 1)*strideWork ];
				cimaga = acoef * WORK[ offsetWork + (3*N + je - 1)*strideWork ];
				crealb = bcoefr * WORK[ offsetWork + (2*N + je - 1)*strideWork ] - bcoefi * WORK[ offsetWork + (3*N + je - 1)*strideWork ];
				cimagb = bcoefi * WORK[ offsetWork + (2*N + je - 1)*strideWork ] + bcoefr * WORK[ offsetWork + (3*N + je - 1)*strideWork ];
				cre2a = acoef * WORK[ offsetWork + (2*N + je)*strideWork ];
				cim2a = acoef * WORK[ offsetWork + (3*N + je)*strideWork ];
				cre2b = bcoefr * WORK[ offsetWork + (2*N + je)*strideWork ] - bcoefi * WORK[ offsetWork + (3*N + je)*strideWork ];
				cim2b = bcoefi * WORK[ offsetWork + (2*N + je)*strideWork ] + bcoefr * WORK[ offsetWork + (3*N + je)*strideWork ];
				for ( jr = 0; jr < je - 1; jr++ ) {
					WORK[ offsetWork + (2*N + jr)*strideWork ] =
						-creala * S[ offsetS + jr*strideS1 + (je-1)*strideS2 ] +
						crealb * P[ offsetP + jr*strideP1 + (je-1)*strideP2 ] -
						cre2a * S[ offsetS + jr*strideS1 + je*strideS2 ] +
						cre2b * P[ offsetP + jr*strideP1 + je*strideP2 ];
					WORK[ offsetWork + (3*N + jr)*strideWork ] =
						-cimaga * S[ offsetS + jr*strideS1 + (je-1)*strideS2 ] +
						cimagb * P[ offsetP + jr*strideP1 + (je-1)*strideP2 ] -
						cim2a * S[ offsetS + jr*strideS1 + je*strideS2 ] +
						cim2b * P[ offsetP + jr*strideP1 + je*strideP2 ];
				}
			} else {
				// Real eigenvalue
				temp = ONE / maxnum( maxnum( Math.abs( S[ offsetS + je*strideS1 + je*strideS2 ] ) * ascale, Math.abs( P[ offsetP + je*strideP1 + je*strideP2 ] ) * bscale ), SAFMIN );
				salfar = ( temp * S[ offsetS + je*strideS1 + je*strideS2 ] ) * ascale;
				sbeta = ( temp * P[ offsetP + je*strideP1 + je*strideP2 ] ) * bscale;
				acoef = sbeta * ascale;
				bcoefr = salfar * bscale;
				bcoefi = ZERO;

				// Scale to avoid underflow
				scale = ONE;
				lsa = ( Math.abs( sbeta ) >= SAFMIN && Math.abs( acoef ) < small );
				lsb = ( Math.abs( salfar ) >= SAFMIN && Math.abs( bcoefr ) < small );
				if ( lsa ) {
					scale = ( small / Math.abs( sbeta ) ) * minnum( anorm, big );
				}
				if ( lsb ) {
					scale = maxnum( scale, ( small / Math.abs( salfar ) ) * minnum( bnorm, big ) );
				}
				if ( lsa || lsb ) {
					scale = minnum( scale, ONE / ( SAFMIN * maxnum( maxnum( ONE, Math.abs( acoef ) ), Math.abs( bcoefr ) ) ) );
					if ( lsa ) {
						acoef = ascale * ( scale * sbeta );
					} else {
						acoef = scale * acoef;
					}
					if ( lsb ) {
						bcoefr = bscale * ( scale * salfar );
					} else {
						bcoefr = scale * bcoefr;
					}
				}
				acoefa = Math.abs( acoef );
				bcoefa = Math.abs( bcoefr );

				// Set initial vector
				WORK[ offsetWork + (2*N + je)*strideWork ] = ONE;
				xmax = ONE;

				// Compute RHS
				for ( jr = 0; jr < je; jr++ ) {
					WORK[ offsetWork + (2*N + jr)*strideWork ] =
						bcoefr * P[ offsetP + jr*strideP1 + je*strideP2 ] -
						acoef * S[ offsetS + jr*strideS1 + je*strideS2 ];
				}
			}

			dmin = maxnum( maxnum( ULP * acoefa * anorm, ULP * bcoefa * bnorm ), SAFMIN );

			// Triangular solve - backward substitution for right eigenvectors
			il2by2 = false;
			for ( j = je - nw; j >= 0; j-- ) {
				if ( !il2by2 && j > 0 ) {
					if ( S[ offsetS + j*strideS1 + (j-1)*strideS2 ] !== ZERO ) {
						il2by2 = true;
						continue;
					}
				}
				BDIAG[ 0 ] = P[ offsetP + j*strideP1 + j*strideP2 ];
				if ( il2by2 ) {
					na = 2;
					BDIAG[ 1 ] = P[ offsetP + (j+1)*strideP1 + (j+1)*strideP2 ];
				} else {
					na = 1;
				}

				// Solve via dlaln2
				dlaln2( false, na, nw, dmin, acoef, S, strideS1, strideS2, offsetS + j*strideS1 + j*strideS2, BDIAG[ 0 ], BDIAG[ 1 ], WORK, strideWork, N * strideWork, offsetWork + 2*N*strideWork + j*strideWork, bcoefr, bcoefi, SUM, 1, 2, 0, scaleOut, xnorm );
				scale = scaleOut[ 0 ];
				temp = xnorm[ 0 ];

				if ( scale < ONE ) {
					for ( jw = 0; jw < nw; jw++ ) {
						for ( jr = 0; jr <= je; jr++ ) {
							WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ] = scale * WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
						}
					}
				}
				xmax = maxnum( scale * xmax, temp );

				// Copy solution to WORK
				for ( jw = 0; jw < nw; jw++ ) {
					for ( ja = 0; ja < na; ja++ ) {
						WORK[ offsetWork + ((jw+2)*N + j + ja)*strideWork ] = SUM[ ja + jw * 2 ];
					}
				}

				// Update RHS
				if ( j > 0 ) {
					xscale = ONE / maxnum( ONE, xmax );
					temp = acoefa * WORK[ offsetWork + j*strideWork ] + bcoefa * WORK[ offsetWork + (N+j)*strideWork ];
					if ( il2by2 ) {
						temp = maxnum( temp, acoefa * WORK[ offsetWork + (j+1)*strideWork ] + bcoefa * WORK[ offsetWork + (N+j+1)*strideWork ] );
					}
					temp = maxnum( maxnum( temp, acoefa ), bcoefa );
					if ( temp > bignum * xscale ) {
						for ( jw = 0; jw < nw; jw++ ) {
							for ( jr = 0; jr <= je; jr++ ) {
								WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ] = xscale * WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
							}
						}
						xmax *= xscale;
					}

					for ( ja = 0; ja < na; ja++ ) {
						if ( ilcplx ) {
							creala = acoef * WORK[ offsetWork + (2*N + j + ja)*strideWork ];
							cimaga = acoef * WORK[ offsetWork + (3*N + j + ja)*strideWork ];
							crealb = bcoefr * WORK[ offsetWork + (2*N + j + ja)*strideWork ] - bcoefi * WORK[ offsetWork + (3*N + j + ja)*strideWork ];
							cimagb = bcoefi * WORK[ offsetWork + (2*N + j + ja)*strideWork ] + bcoefr * WORK[ offsetWork + (3*N + j + ja)*strideWork ];
							for ( jr = 0; jr < j; jr++ ) {
								WORK[ offsetWork + (2*N + jr)*strideWork ] = WORK[ offsetWork + (2*N + jr)*strideWork ] -
									creala * S[ offsetS + jr*strideS1 + (j+ja)*strideS2 ] +
									crealb * P[ offsetP + jr*strideP1 + (j+ja)*strideP2 ];
								WORK[ offsetWork + (3*N + jr)*strideWork ] = WORK[ offsetWork + (3*N + jr)*strideWork ] -
									cimaga * S[ offsetS + jr*strideS1 + (j+ja)*strideS2 ] +
									cimagb * P[ offsetP + jr*strideP1 + (j+ja)*strideP2 ];
							}
						} else {
							creala = acoef * WORK[ offsetWork + (2*N + j + ja)*strideWork ];
							crealb = bcoefr * WORK[ offsetWork + (2*N + j + ja)*strideWork ];
							for ( jr = 0; jr < j; jr++ ) {
								WORK[ offsetWork + (2*N + jr)*strideWork ] = WORK[ offsetWork + (2*N + jr)*strideWork ] -
									creala * S[ offsetS + jr*strideS1 + (j+ja)*strideS2 ] +
									crealb * P[ offsetP + jr*strideP1 + (j+ja)*strideP2 ];
							}
						}
					}
				}

				il2by2 = false;
			}

			// Back-transform or copy eigenvectors
			ieig -= nw;
			if ( ilback ) {
				for ( jw = 0; jw < nw; jw++ ) {
					for ( jr = 0; jr < N; jr++ ) {
						WORK[ offsetWork + ((jw+4)*N + jr)*strideWork ] = WORK[ offsetWork + ((jw+2)*N)*strideWork ] * VR[ offsetVR + jr*strideVR1 ];
					}
					for ( jc = 1; jc <= je; jc++ ) {
						for ( jr = 0; jr < N; jr++ ) {
							WORK[ offsetWork + ((jw+4)*N + jr)*strideWork ] += WORK[ offsetWork + ((jw+2)*N + jc)*strideWork ] * VR[ offsetVR + jr*strideVR1 + jc*strideVR2 ];
						}
					}
				}
				for ( jw = 0; jw < nw; jw++ ) {
					for ( jr = 0; jr < N; jr++ ) {
						VR[ offsetVR + jr*strideVR1 + (ieig + jw)*strideVR2 ] = WORK[ offsetWork + ((jw+4)*N + jr)*strideWork ];
					}
				}
				iend = N;
			} else {
				for ( jw = 0; jw < nw; jw++ ) {
					for ( jr = 0; jr < N; jr++ ) {
						VR[ offsetVR + jr*strideVR1 + (ieig + jw)*strideVR2 ] = WORK[ offsetWork + ((jw+2)*N + jr)*strideWork ];
					}
				}
				iend = je + 1;
			}

			// Normalize eigenvectors
			xmax = ZERO;
			if ( ilcplx ) {
				for ( j = 0; j < iend; j++ ) {
					xmax = maxnum( xmax, Math.abs( VR[ offsetVR + j*strideVR1 + ieig*strideVR2 ] ) +
						Math.abs( VR[ offsetVR + j*strideVR1 + (ieig+1)*strideVR2 ] ));
				}
			} else {
				for ( j = 0; j < iend; j++ ) {
					xmax = maxnum( xmax, Math.abs( VR[ offsetVR + j*strideVR1 + ieig*strideVR2 ] ) );
				}
			}

			if ( xmax > SAFMIN ) {
				xscale = ONE / xmax;
				for ( jw = 0; jw < nw; jw++ ) {
					for ( jr = 0; jr < iend; jr++ ) {
						VR[ offsetVR + jr*strideVR1 + (ieig + jw)*strideVR2 ] = xscale * VR[ offsetVR + jr*strideVR1 + (ieig + jw)*strideVR2 ];
					}
				}
			}
		}
	}

	return 0;
}


// EXPORTS //

export default dtgevc;
