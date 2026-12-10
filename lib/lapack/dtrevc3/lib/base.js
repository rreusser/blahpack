/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, no-var, max-statements */

// MODULES //

import { maxnum } from '../../../util.js';
import daxpy from '../../../blas/daxpy/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dgemm from '../../../blas/dgemm/lib/base.js';
import dgemv from '../../../blas/dgemv/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlaln2 from '../../dlaln2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

// Machine constants (hoisted to module scope)
const UNFL = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

// Smallest and largest block sizes of the blocked back-transformation (the reference's PARAMETERs):
const NBMIN = 8;
const NBMAX = 128;

// Scratch array for dlaln2 output X (2x2)
const X = new Float64Array( 4 );

// Type of each vector in a block (the reference's fixed-size ISCOMPLEX(NBMAX), 1-based): 0 real, 1 first and -1 second column of a complex pair
const ISCOMPLEX = new Int32Array( 129 ); // NBMAX + 1

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const XNORM_OUT = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (MAXWRK, its workspace query): `max( 1, N + 2*N*NB )`, with `NB` the block size of the back-transformation.
*
* @private
* @param {string} side - `'right'`, `'left'`, or `'both'`
* @param {string} howmny - `'all'`, `'backtransform'`, or `'selected'`
* @param {NonNegativeInteger} N - order of the matrix T
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( side, howmny, N ) {
	const nb = ilaenv( 1, 'DTREVC', side.charAt( 0 ).toUpperCase() + howmny.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );
	return Math.max( 1, N + ( 2 * N * nb ) );
}


// MAIN //

/**
* Computes some or all of the right and/or left eigenvectors of a real
* upper quasi-triangular matrix T.
*
* The right eigenvector x and the left eigenvector y of T corresponding
* to an eigenvalue w are defined by:
*   T·x = w·x,     yᵀ · T = w · yᵀ
*
* As in the reference, the back-transformation (`howmny = 'backtransform'`) is
* blocked, NB vectors at a time with dgemm, when the workspace has at least
* `N + 2*N*NBMIN` (NBMIN = 8) elements, with `NB = min( floor((length-N)/(2*N)), 128 )`;
* otherwise it is done one vector at a time with dgemv.
*
* @private
* @param {('left'|'right'|'both')} side - `'right'`, `'left'`, or `'both'`
* @param {('all'|'backtransform'|'selected')} howmny - `'all'`, `'backtransform'`, or `'selected'`
* @param {Uint8Array} SELECT - boolean selection array (used only if howmny=`'selected'`)
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - offset for SELECT
* @param {NonNegativeInteger} N - order of matrix T
* @param {Float64Array} T - quasi-triangular Schur matrix (N x N)
* @param {integer} strideT1 - first dimension stride of T
* @param {integer} strideT2 - second dimension stride of T
* @param {NonNegativeInteger} offsetT - offset for T
* @param {Float64Array} VL - left eigenvector matrix (N x MM)
* @param {integer} strideVL1 - first dimension stride of VL
* @param {integer} strideVL2 - second dimension stride of VL
* @param {NonNegativeInteger} offsetVL - offset for VL
* @param {Float64Array} VR - right eigenvector matrix (N x MM)
* @param {integer} strideVR1 - first dimension stride of VR
* @param {integer} strideVR2 - second dimension stride of VR
* @param {NonNegativeInteger} offsetVR - offset for VR
* @param {NonNegativeInteger} mm - number of columns available in VL/VR
* @param {Int32Array} M - output (length-1 array): the number of columns in the arrays VL and/or VR actually used to store the eigenvectors
* @param {Float64Array} WORK - workspace; length from `offsetWork` at least `max(1,3*N)`; when back-transforming, a length of at least `N + 2*N*8` enables the blocked back-transformation, and `N + 2*N*NB` (NB from `ilaenv`) is optimal
* @param {integer} strideWork - stride for WORK (must be 1)
* @param {NonNegativeInteger} offsetWork - offset for WORK
* @returns {integer} status code (0 = success)
*/
function dtrevc3( side, howmny, SELECT, strideSELECT, offsetSELECT, N, T, strideT1, strideT2, offsetT, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, mm, M, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const xnormOut = XNORM_OUT;
	let remax, scale, xnorm, vcrit, smin, emax, vmax, beta, pair, jnxt, rec;
	let smlnum, bignum, lwork, ki2, wr, wi, ip, is, ki, ii, iv, nb, c1, c2, j1, j2, j, k, m;

	// Decode side
	const sT1 = strideT1;
	const sT2 = strideT2;
	const oT = offsetT;

	const bothv = ( side === 'both' );
	const rightv = ( side === 'right' ) || bothv;
	const leftv = ( side === 'left' ) || bothv;

	const over = ( howmny === 'backtransform' );
	const somev = ( howmny === 'selected' );

	// Quick return (M is 0 either way when N = 0)
	if ( N === 0 ) {
		M[ 0 ] = 0;
		return 0;
	}

	// As in the reference, use the blocked back-transformation (NB vectors at a time, with dgemm) when back-transforming and WORK has room for at least NBMIN of them; otherwise NB = 1 (dgemv, one vector at a time):
	lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
	if ( over && lwork >= N + ( 2 * N * NBMIN ) ) {
		nb = Math.floor( ( lwork - N ) / ( 2 * N ) );
		nb = Math.min( nb, NBMAX );
		dlaset( 'all', N, 1 + ( 2 * nb ), ZERO, ZERO, WORK, 1, N, offsetWork );
	} else {
		nb = 1;
	}

	smlnum = UNFL * ( N / ULP );
	bignum = ( ONE - ULP ) / smlnum;

	// Compute 1-norm of each column of strictly upper triangular part
	// WORK[0..N-1] stores column norms (0-based)
	WORK[ offsetWork ] = ZERO;
	for ( j = 1; j < N; j++ ) {
		WORK[ offsetWork + j ] = ZERO;
		for ( k = 0; k < j; k++ ) {
			WORK[ offsetWork + j ] += Math.abs( T[ oT + k * sT1 + j * sT2 ] );
		}
	}

	// WORK layout (the reference's), an N-by-(1+2*NB) column-major matrix:
	// column 0: column 1-norms of T;
	// columns 1..NB (Fortran IV = 1..NB): the vectors being computed (with NB = 1, columns 1 and 2 hold one real vector, or the real and imaginary parts of a complex one);
	// columns NB+1..2*NB: the back-transformed block (blocked path only).
	// Fortran WORK(i + IV*N), i = 1..N, is WORK[offsetWork + (i-1) + IV*N].

	// Determine M (number of columns)
	if ( somev ) {
		m = 0;
		pair = false;
		for ( j = 0; j < N; j++ ) {
			if ( pair ) {
				pair = false;
				SELECT[ offsetSELECT + j * strideSELECT ] = 0;
			} else if ( j < N - 1 ) {
				if ( T[ oT + ( j + 1 ) * sT1 + j * sT2 ] === ZERO ) {
					if ( SELECT[ offsetSELECT + j * strideSELECT ] ) {
						m += 1;
					}
				} else {
					pair = true;
					if ( SELECT[ offsetSELECT + j * strideSELECT ] || SELECT[ offsetSELECT + ( j + 1 ) * strideSELECT ] ) {
						// Standardize SELECT: a selected pair is flagged on its first column.
						SELECT[ offsetSELECT + j * strideSELECT ] = 1;
						m += 2;
					}
				}
			} else if ( SELECT[ offsetSELECT + j * strideSELECT ] ) {
				m += 1;
			}
		}
	} else {
		m = N;
	}
	M[ 0 ] = m;

	// ============================================================
	// Compute right eigenvectors
	// ============================================================
	if ( rightv ) {
		iv = 2;
		if ( nb > 2 ) {
			iv = nb;
		}
		ip = 0;
		is = m - 1; // 0-based column index in VR (counting from right)

		for ( ki = N - 1; ki >= 0; ki-- ) {
			if ( ip === -1 ) {
				// Previous was second of pair, so this is first; skip
				ip = 1;
				continue;
			} else if ( ki === 0 ) {
				ip = 0;
			} else if ( T[ oT + ki * sT1 + ( ki - 1 ) * sT2 ] === ZERO ) {
				ip = 0;
			} else {
				ip = -1;
			}

			if ( somev ) {
				if ( ip === 0 ) {
					if ( !SELECT[ offsetSELECT + ki * strideSELECT ] ) {
						continue;
					}
				} else if ( !SELECT[ offsetSELECT + ( ki - 1 ) * strideSELECT ] ) {
					continue;
				}
			}

			// Compute the eigenvalue (wr, wi)
			wr = T[ oT + ki * sT1 + ki * sT2 ];
			wi = ZERO;
			if ( ip !== 0 ) {
				wi = Math.sqrt( Math.abs( T[ oT + ki * sT1 + ( ki - 1 ) * sT2 ] ) ) *
					Math.sqrt( Math.abs( T[ oT + ( ki - 1 ) * sT1 + ki * sT2 ] ) );
			}
			smin = maxnum( ULP * ( Math.abs( wr ) + Math.abs( wi ) ), smlnum );

			// Columns IV-1 and IV of WORK (Fortran numbering) hold the vector being computed:
			c1 = offsetWork + ( ( iv - 1 ) * N );
			c2 = offsetWork + ( iv * N );

			if ( ip === 0 ) {
				// Real right eigenvector
				// IV=2 in Fortran (1-based), maps to column index 2 in WORK layout
				// WORK(k + 2*N) in Fortran 1-based = WORK[offsetWork + 2*N + (k-1)] in 0-based

				WORK[ c2 + ki ] = ONE;

				// Form right-hand side
				for ( k = 0; k < ki; k++ ) {
					WORK[ c2 + k ] = -T[ oT + k * sT1 + ki * sT2 ];
				}

				// Solve upper quasi-triangular system
				jnxt = ki - 1;
				for ( j = ki - 1; j >= 0; j-- ) {
					if ( j > jnxt ) {
						continue;
					}
					j1 = j;
					j2 = j;
					jnxt = j - 1;
					if ( j > 0 ) {
						if ( T[ oT + j * sT1 + ( j - 1 ) * sT2 ] !== ZERO ) {
							j1 = j - 1;
							jnxt = j - 2;
						}
					}

					if ( j1 === j2 ) {
						// 1x1 diagonal block
						dlaln2( false, 1, 1, smin, ONE, T, sT1, sT2, oT + j * sT1 + j * sT2, ONE, ONE, WORK, 1, N, c2 + j, wr, ZERO, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];
						xnorm = xnormOut[ 0 ];

						if ( xnorm > ONE ) {
							if ( WORK[ offsetWork + j ] > bignum / xnorm ) {
								X[ 0 ] /= xnorm;
								scale /= xnorm;
							}
						}

						if ( scale !== ONE ) {
							dscal( ki + 1, scale, WORK, 1, c2 );
						}
						WORK[ c2 + j ] = X[ 0 ];

						// Update right-hand side
						daxpy( j, -X[ 0 ], T, sT1, oT + j * sT2, WORK, 1, c2 );
					} else {
						// 2x2 diagonal block
						dlaln2( false, 2, 1, smin, ONE, T, sT1, sT2, oT + ( j - 1 ) * sT1 + ( j - 1 ) * sT2, ONE, ONE, WORK, 1, N, c2 + ( j - 1 ), wr, ZERO, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];
						xnorm = xnormOut[ 0 ];

						if ( xnorm > ONE ) {
							beta = maxnum( WORK[ offsetWork + j - 1 ], WORK[ offsetWork + j ] );
							if ( beta > bignum / xnorm ) {
								X[ 0 ] /= xnorm;
								X[ 1 ] /= xnorm;
								scale /= xnorm;
							}
						}

						if ( scale !== ONE ) {
							dscal( ki + 1, scale, WORK, 1, c2 );
						}
						WORK[ c2 + j - 1 ] = X[ 0 ];
						WORK[ c2 + j ] = X[ 1 ];

						// Update right-hand side
						daxpy( j - 1, -X[ 0 ], T, sT1, oT + ( j - 1 ) * sT2, WORK, 1, c2 );
						daxpy( j - 1, -X[ 1 ], T, sT1, oT + j * sT2, WORK, 1, c2 );
					}
				}

				// Copy the vector x or Q*x to VR and normalize
				if ( !over ) {
					// No back-transform: copy to VR(:, is)
					dcopy( ki + 1, WORK, 1, c2, VR, strideVR1, offsetVR + is * strideVR2 );

					ii = idamax( ki + 1, VR, strideVR1, offsetVR + is * strideVR2 );
					remax = ONE / Math.abs( VR[ offsetVR + ii * strideVR1 + is * strideVR2 ] );
					dscal( ki + 1, remax, VR, strideVR1, offsetVR + is * strideVR2 );

					for ( k = ki + 1; k < N; k++ ) {
						VR[ offsetVR + k * strideVR1 + is * strideVR2 ] = ZERO;
					}
				} else if ( nb === 1 ) {
					// Back-transform with GEMV: Q*x
					if ( ki > 0 ) {
						dgemv( 'no-transpose', N, ki, ONE, VR, strideVR1, strideVR2, offsetVR, WORK, 1, c2, WORK[ c2 + ki ], VR, strideVR1, offsetVR + ki * strideVR2 );
					} else {
						dscal( N, WORK[ c2 + ki ], VR, strideVR1, offsetVR + ki * strideVR2 );
					}

					ii = idamax( N, VR, strideVR1, offsetVR + ki * strideVR2 );
					remax = ONE / Math.abs( VR[ offsetVR + ii * strideVR1 + ki * strideVR2 ] );
					dscal( N, remax, VR, strideVR1, offsetVR + ki * strideVR2 );
				} else {
					// Blocked: zero the rest of the vector and defer its back-transform
					for ( k = ki + 1; k < N; k++ ) {
						WORK[ c2 + k ] = ZERO;
					}
					ISCOMPLEX[ iv ] = ip;
				}
			} else {
				// Complex right eigenvector (ip === -1)
				// Uses two columns: IV-1 (real) and IV (imag) in Fortran
				// In our layout: columns at offsets N and 2N in WORK

				if ( Math.abs( T[ oT + ( ki - 1 ) * sT1 + ki * sT2 ] ) >= Math.abs( T[ oT + ki * sT1 + ( ki - 1 ) * sT2 ] ) ) {
					WORK[ c1 + ki - 1 ] = ONE;
					WORK[ c2 + ki ] = wi / T[ oT + ( ki - 1 ) * sT1 + ki * sT2 ];
				} else {
					WORK[ c1 + ki - 1 ] = -wi / T[ oT + ki * sT1 + ( ki - 1 ) * sT2 ];
					WORK[ c2 + ki ] = ONE;
				}
				WORK[ c1 + ki ] = ZERO;
				WORK[ c2 + ki - 1 ] = ZERO;

				// Form right-hand side
				for ( k = 0; k < ki - 1; k++ ) {
					WORK[ c1 + k ] = -WORK[ c1 + ki - 1 ] * T[ oT + k * sT1 + ( ki - 1 ) * sT2 ];
					WORK[ c2 + k ] = -WORK[ c2 + ki ] * T[ oT + k * sT1 + ki * sT2 ];
				}

				// Solve upper quasi-triangular system
				jnxt = ki - 2;
				for ( j = ki - 2; j >= 0; j-- ) {
					if ( j > jnxt ) {
						continue;
					}
					j1 = j;
					j2 = j;
					jnxt = j - 1;
					if ( j > 0 ) {
						if ( T[ oT + j * sT1 + ( j - 1 ) * sT2 ] !== ZERO ) {
							j1 = j - 1;
							jnxt = j - 2;
						}
					}

					if ( j1 === j2 ) {
						// 1x1 diagonal block
						dlaln2( false, 1, 2, smin, ONE, T, sT1, sT2, oT + j * sT1 + j * sT2, ONE, ONE, WORK, 1, N, c1 + j, wr, wi, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];
						xnorm = xnormOut[ 0 ];

						if ( xnorm > ONE ) {
							if ( WORK[ offsetWork + j ] > bignum / xnorm ) {
								X[ 0 ] /= xnorm;
								X[ 2 ] /= xnorm;
								scale /= xnorm;
							}
						}

						if ( scale !== ONE ) {
							dscal( ki + 1, scale, WORK, 1, c1 );
							dscal( ki + 1, scale, WORK, 1, c2 );
						}
						WORK[ c1 + j ] = X[ 0 ];
						WORK[ c2 + j ] = X[ 2 ];

						// Update right-hand side
						daxpy( j, -X[ 0 ], T, sT1, oT + j * sT2, WORK, 1, c1 );
						daxpy( j, -X[ 2 ], T, sT1, oT + j * sT2, WORK, 1, c2 );
					} else {
						// 2x2 diagonal block
						dlaln2( false, 2, 2, smin, ONE, T, sT1, sT2, oT + ( j - 1 ) * sT1 + ( j - 1 ) * sT2, ONE, ONE, WORK, 1, N, c1 + j - 1, wr, wi, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];
						xnorm = xnormOut[ 0 ];

						if ( xnorm > ONE ) {
							beta = maxnum( WORK[ offsetWork + j - 1 ], WORK[ offsetWork + j ] );
							if ( beta > bignum / xnorm ) {
								rec = ONE / xnorm;
								X[ 0 ] *= rec;
								X[ 2 ] *= rec;
								X[ 1 ] *= rec;
								X[ 3 ] *= rec;
								scale *= rec;
							}
						}

						if ( scale !== ONE ) {
							dscal( ki + 1, scale, WORK, 1, c1 );
							dscal( ki + 1, scale, WORK, 1, c2 );
						}
						WORK[ c1 + j - 1 ] = X[ 0 ];
						WORK[ c1 + j ] = X[ 1 ];
						WORK[ c2 + j - 1 ] = X[ 2 ];
						WORK[ c2 + j ] = X[ 3 ];

						// Update right-hand side
						daxpy( j - 1, -X[ 0 ], T, sT1, oT + ( j - 1 ) * sT2, WORK, 1, c1 );
						daxpy( j - 1, -X[ 1 ], T, sT1, oT + j * sT2, WORK, 1, c1 );
						daxpy( j - 1, -X[ 2 ], T, sT1, oT + ( j - 1 ) * sT2, WORK, 1, c2 );
						daxpy( j - 1, -X[ 3 ], T, sT1, oT + j * sT2, WORK, 1, c2 );
					}
				}

				// Copy vector x or Q*x to VR and normalize
				if ( !over ) {
					dcopy( ki + 1, WORK, 1, c1, VR, strideVR1, offsetVR + ( is - 1 ) * strideVR2 );
					dcopy( ki + 1, WORK, 1, c2, VR, strideVR1, offsetVR + is * strideVR2 );

					emax = ZERO;
					for ( k = 0; k <= ki; k++ ) {
						emax = maxnum( emax, Math.abs( VR[ offsetVR + k * strideVR1 + ( is - 1 ) * strideVR2 ] ) +
							Math.abs( VR[ offsetVR + k * strideVR1 + is * strideVR2 ] ) );
					}
					remax = ONE / emax;
					dscal( ki + 1, remax, VR, strideVR1, offsetVR + ( is - 1 ) * strideVR2 );
					dscal( ki + 1, remax, VR, strideVR1, offsetVR + is * strideVR2 );

					for ( k = ki + 1; k < N; k++ ) {
						VR[ offsetVR + k * strideVR1 + ( is - 1 ) * strideVR2 ] = ZERO;
						VR[ offsetVR + k * strideVR1 + is * strideVR2 ] = ZERO;
					}
				} else if ( nb === 1 ) {
					// Back-transform with GEMV
					if ( ki > 1 ) {
						dgemv( 'no-transpose', N, ki - 1, ONE, VR, strideVR1, strideVR2, offsetVR, WORK, 1, c1, WORK[ c1 + ki - 1 ], VR, strideVR1, offsetVR + ( ki - 1 ) * strideVR2 );
						dgemv( 'no-transpose', N, ki - 1, ONE, VR, strideVR1, strideVR2, offsetVR, WORK, 1, c2, WORK[ c2 + ki ], VR, strideVR1, offsetVR + ki * strideVR2 );
					} else {
						dscal( N, WORK[ c1 + ki - 1 ], VR, strideVR1, offsetVR + ( ki - 1 ) * strideVR2 );
						dscal( N, WORK[ c2 + ki ], VR, strideVR1, offsetVR + ki * strideVR2 );
					}

					emax = ZERO;
					for ( k = 0; k < N; k++ ) {
						emax = maxnum( emax, Math.abs( VR[ offsetVR + k * strideVR1 + ( ki - 1 ) * strideVR2 ] ) +
							Math.abs( VR[ offsetVR + k * strideVR1 + ki * strideVR2 ] ) );
					}
					remax = ONE / emax;
					dscal( N, remax, VR, strideVR1, offsetVR + ( ki - 1 ) * strideVR2 );
					dscal( N, remax, VR, strideVR1, offsetVR + ki * strideVR2 );
				} else {
					// Blocked: zero the rest of the vectors and defer their back-transform
					for ( k = ki + 1; k < N; k++ ) {
						WORK[ c1 + k ] = ZERO;
						WORK[ c2 + k ] = ZERO;
					}
					ISCOMPLEX[ iv - 1 ] = -ip;
					ISCOMPLEX[ iv ] = ip;
					iv -= 1;
				}
			}

			if ( nb > 1 ) {
				// Blocked back-transform: once the block of vectors is full, or the last one is in, form VR*WORK with dgemm, normalize, and copy it into VR:
				ki2 = ( ip === 0 ) ? ki : ki - 1;
				if ( iv <= 2 || ki2 === 0 ) {
					dgemm( 'no-transpose', 'no-transpose', N, nb - iv + 1, ki2 + 1 + nb - iv, ONE, VR, strideVR1, strideVR2, offsetVR, WORK, 1, N, offsetWork + ( iv * N ), ZERO, WORK, 1, N, offsetWork + ( ( nb + iv ) * N ) );
					remax = ONE; // Reassigned at each block's first column (never the second of a pair)
					for ( k = iv; k <= nb; k++ ) {
						if ( ISCOMPLEX[ k ] === 0 ) {
							ii = idamax( N, WORK, 1, offsetWork + ( ( nb + k ) * N ) );
							remax = ONE / Math.abs( WORK[ offsetWork + ii + ( ( nb + k ) * N ) ] );
						} else if ( ISCOMPLEX[ k ] === 1 ) {
							// First column of a complex pair (the second reuses its remax):
							emax = ZERO;
							for ( ii = 0; ii < N; ii++ ) {
								emax = maxnum( emax, Math.abs( WORK[ offsetWork + ii + ( ( nb + k ) * N ) ] ) + Math.abs( WORK[ offsetWork + ii + ( ( nb + k + 1 ) * N ) ] ) );
							}
							remax = ONE / emax;
						}
						dscal( N, remax, WORK, 1, offsetWork + ( ( nb + k ) * N ) );
					}
					dlacpy( 'all', N, nb - iv + 1, WORK, 1, N, offsetWork + ( ( nb + iv ) * N ), VR, strideVR1, strideVR2, offsetVR + ( ki2 * strideVR2 ) );
					iv = nb;
				} else {
					iv -= 1;
				}
			}
			is -= 1;
			if ( ip !== 0 ) {
				is -= 1;
			}
		}
	}

	// ============================================================
	// Compute left eigenvectors
	// ============================================================
	if ( leftv ) {
		iv = 1;
		ip = 0;
		is = 0; // 0-based column index in VL

		for ( ki = 0; ki < N; ki++ ) {
			if ( ip === 1 ) {
				// Previous was first of pair, this is second; skip
				ip = -1;
				continue;
			} else if ( ki === N - 1 ) {
				ip = 0;
			} else if ( T[ oT + ( ki + 1 ) * sT1 + ki * sT2 ] === ZERO ) {
				ip = 0;
			} else {
				ip = 1;
			}

			if ( somev ) {
				if ( !SELECT[ offsetSELECT + ki * strideSELECT ] ) {
					continue;
				}
			}

			// Compute eigenvalue (wr, wi)
			wr = T[ oT + ki * sT1 + ki * sT2 ];
			wi = ZERO;
			if ( ip !== 0 ) {
				wi = Math.sqrt( Math.abs( T[ oT + ki * sT1 + ( ki + 1 ) * sT2 ] ) ) *
					Math.sqrt( Math.abs( T[ oT + ( ki + 1 ) * sT1 + ki * sT2 ] ) );
			}
			smin = maxnum( ULP * ( Math.abs( wr ) + Math.abs( wi ) ), smlnum );

			// Columns IV and IV+1 of WORK (Fortran numbering) hold the vector being computed:
			c1 = offsetWork + ( iv * N );
			c2 = offsetWork + ( ( iv + 1 ) * N );

			if ( ip === 0 ) {
				// Real left eigenvector
				WORK[ c1 + ki ] = ONE;

				// Form right-hand side
				for ( k = ki + 1; k < N; k++ ) {
					WORK[ c1 + k ] = -T[ oT + ki * sT1 + k * sT2 ];
				}

				// Solve transposed quasi-triangular system
				vmax = ONE;
				vcrit = bignum;

				jnxt = ki + 1;
				for ( j = ki + 1; j < N; j++ ) {
					if ( j < jnxt ) {
						continue;
					}
					j1 = j;
					j2 = j;
					jnxt = j + 1;
					if ( j < N - 1 ) {
						if ( T[ oT + ( j + 1 ) * sT1 + j * sT2 ] !== ZERO ) {
							j2 = j + 1;
							jnxt = j + 2;
						}
					}

					if ( j1 === j2 ) {
						// 1x1 diagonal block
						if ( WORK[ offsetWork + j ] > vcrit ) {
							rec = ONE / vmax;
							dscal( N - ki, rec, WORK, 1, c1 + ki );
							vmax = ONE;
							vcrit = bignum;
						}

						WORK[ c1 + j ] -= ddot( j - ki - 1, T, sT1, oT + ( ki + 1 ) * sT1 + j * sT2, WORK, 1, c1 + ki + 1 );

						dlaln2( false, 1, 1, smin, ONE, T, sT1, sT2, oT + j * sT1 + j * sT2, ONE, ONE, WORK, 1, N, c1 + j, wr, ZERO, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];

						if ( scale !== ONE ) {
							dscal( N - ki, scale, WORK, 1, c1 + ki );
						}
						WORK[ c1 + j ] = X[ 0 ];
						vmax = maxnum( Math.abs( WORK[ c1 + j ] ), vmax );
						vcrit = bignum / vmax;
					} else {
						// 2x2 diagonal block
						beta = maxnum( WORK[ offsetWork + j ], WORK[ offsetWork + j + 1 ] );
						if ( beta > vcrit ) {
							rec = ONE / vmax;
							dscal( N - ki, rec, WORK, 1, c1 + ki );
							vmax = ONE;
							vcrit = bignum;
						}

						WORK[ c1 + j ] -= ddot( j - ki - 1, T, sT1, oT + ( ki + 1 ) * sT1 + j * sT2, WORK, 1, c1 + ki + 1 );

						WORK[ c1 + j + 1 ] -= ddot( j - ki - 1, T, sT1, oT + ( ki + 1 ) * sT1 + ( j + 1 ) * sT2, WORK, 1, c1 + ki + 1 );

						dlaln2( true, 2, 1, smin, ONE, T, sT1, sT2, oT + j * sT1 + j * sT2, ONE, ONE, WORK, 1, N, c1 + j, wr, ZERO, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];

						if ( scale !== ONE ) {
							dscal( N - ki, scale, WORK, 1, c1 + ki );
						}
						WORK[ c1 + j ] = X[ 0 ];
						WORK[ c1 + j + 1 ] = X[ 1 ];

						vmax = maxnum( maxnum( Math.abs( WORK[ c1 + j ] ), Math.abs( WORK[ c1 + j + 1 ] ) ), vmax );
						vcrit = bignum / vmax;
					}
				}

				// Copy the vector x or Q*x to VL and normalize
				if ( !over ) {
					dcopy( N - ki, WORK, 1, c1 + ki, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 );

					ii = idamax( N - ki, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 ) + ki;
					remax = ONE / Math.abs( VL[ offsetVL + ii * strideVL1 + is * strideVL2 ] );
					dscal( N - ki, remax, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 );

					for ( k = 0; k < ki; k++ ) {
						VL[ offsetVL + k * strideVL1 + is * strideVL2 ] = ZERO;
					}
				} else if ( nb === 1 ) {
					// Back-transform: Q*x
					if ( ki < N - 1 ) {
						dgemv( 'no-transpose', N, N - ki - 1, ONE, VL, strideVL1, strideVL2, offsetVL + ( ki + 1 ) * strideVL2, WORK, 1, c1 + ki + 1, WORK[ c1 + ki ], VL, strideVL1, offsetVL + ki * strideVL2 );
					} else {
						dscal( N, WORK[ c1 + ki ], VL, strideVL1, offsetVL + ki * strideVL2 );
					}

					ii = idamax( N, VL, strideVL1, offsetVL + ki * strideVL2 );
					remax = ONE / Math.abs( VL[ offsetVL + ii * strideVL1 + ki * strideVL2 ] );
					dscal( N, remax, VL, strideVL1, offsetVL + ki * strideVL2 );
				} else {
					// Blocked: zero the rest of the vector and defer its back-transform
					for ( k = 0; k < ki; k++ ) {
						WORK[ c1 + k ] = ZERO;
					}
					ISCOMPLEX[ iv ] = ip;
				}
			} else {
				// Complex left eigenvector (ip === 1)
				// Uses two columns: IV=1 (real) and IV+1=2 (imag) in Fortran
				// In our layout: columns at offsets N and 2N in WORK

				if ( Math.abs( T[ oT + ki * sT1 + ( ki + 1 ) * sT2 ] ) >= Math.abs( T[ oT + ( ki + 1 ) * sT1 + ki * sT2 ] ) ) {
					WORK[ c1 + ki ] = wi / T[ oT + ki * sT1 + ( ki + 1 ) * sT2 ];
					WORK[ c2 + ki + 1 ] = ONE;
				} else {
					WORK[ c1 + ki ] = ONE;
					WORK[ c2 + ki + 1 ] = -wi / T[ oT + ( ki + 1 ) * sT1 + ki * sT2 ];
				}
				WORK[ c1 + ki + 1 ] = ZERO;
				WORK[ c2 + ki ] = ZERO;

				// Form right-hand side
				for ( k = ki + 2; k < N; k++ ) {
					WORK[ c1 + k ] = -WORK[ c1 + ki ] * T[ oT + ki * sT1 + k * sT2 ];
					WORK[ c2 + k ] = -WORK[ c2 + ki + 1 ] * T[ oT + ( ki + 1 ) * sT1 + k * sT2 ];
				}

				// Solve transposed quasi-triangular system
				vmax = ONE;
				vcrit = bignum;

				jnxt = ki + 2;
				for ( j = ki + 2; j < N; j++ ) {
					if ( j < jnxt ) {
						continue;
					}
					j1 = j;
					j2 = j;
					jnxt = j + 1;
					if ( j < N - 1 ) {
						if ( T[ oT + ( j + 1 ) * sT1 + j * sT2 ] !== ZERO ) {
							j2 = j + 1;
							jnxt = j + 2;
						}
					}

					if ( j1 === j2 ) {
						// 1x1 diagonal block
						if ( WORK[ offsetWork + j ] > vcrit ) {
							rec = ONE / vmax;
							dscal( N - ki, rec, WORK, 1, c1 + ki );
							dscal( N - ki, rec, WORK, 1, c2 + ki );
							vmax = ONE;
							vcrit = bignum;
						}

						WORK[ c1 + j ] -= ddot( j - ki - 2, T, sT1, oT + ( ki + 2 ) * sT1 + j * sT2, WORK, 1, c1 + ki + 2 );
						WORK[ c2 + j ] -= ddot( j - ki - 2, T, sT1, oT + ( ki + 2 ) * sT1 + j * sT2, WORK, 1, c2 + ki + 2 );

						// Note: -wi for left eigenvectors (conjugate)
						dlaln2( false, 1, 2, smin, ONE, T, sT1, sT2, oT + j * sT1 + j * sT2, ONE, ONE, WORK, 1, N, c1 + j, wr, -wi, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];

						if ( scale !== ONE ) {
							dscal( N - ki, scale, WORK, 1, c1 + ki );
							dscal( N - ki, scale, WORK, 1, c2 + ki );
						}
						WORK[ c1 + j ] = X[ 0 ];
						WORK[ c2 + j ] = X[ 2 ];
						vmax = maxnum( maxnum( Math.abs( WORK[ c1 + j ] ), Math.abs( WORK[ c2 + j ] ) ), vmax );
						vcrit = bignum / vmax;
					} else {
						// 2x2 diagonal block
						beta = maxnum( WORK[ offsetWork + j ], WORK[ offsetWork + j + 1 ] );
						if ( beta > vcrit ) {
							rec = ONE / vmax;
							dscal( N - ki, rec, WORK, 1, c1 + ki );
							dscal( N - ki, rec, WORK, 1, c2 + ki );
							vmax = ONE;
							vcrit = bignum;
						}

						WORK[ c1 + j ] -= ddot( j - ki - 2, T, sT1, oT + ( ki + 2 ) * sT1 + j * sT2, WORK, 1, c1 + ki + 2 );
						WORK[ c2 + j ] -= ddot( j - ki - 2, T, sT1, oT + ( ki + 2 ) * sT1 + j * sT2, WORK, 1, c2 + ki + 2 );
						WORK[ c1 + j + 1 ] -= ddot( j - ki - 2, T, sT1, oT + ( ki + 2 ) * sT1 + ( j + 1 ) * sT2, WORK, 1, c1 + ki + 2 );
						WORK[ c2 + j + 1 ] -= ddot( j - ki - 2, T, sT1, oT + ( ki + 2 ) * sT1 + ( j + 1 ) * sT2, WORK, 1, c2 + ki + 2 );

						dlaln2( true, 2, 2, smin, ONE, T, sT1, sT2, oT + j * sT1 + j * sT2, ONE, ONE, WORK, 1, N, c1 + j, wr, -wi, X, 1, 2, 0, scaleOut, xnormOut );
						scale = scaleOut[ 0 ];

						if ( scale !== ONE ) {
							dscal( N - ki, scale, WORK, 1, c1 + ki );
							dscal( N - ki, scale, WORK, 1, c2 + ki );
						}
						WORK[ c1 + j ] = X[ 0 ];
						WORK[ c1 + j + 1 ] = X[ 1 ];
						WORK[ c2 + j ] = X[ 2 ];
						WORK[ c2 + j + 1 ] = X[ 3 ];
						vmax = maxnum( maxnum( maxnum( maxnum( Math.abs( X[ 0 ] ), Math.abs( X[ 2 ] ) ), Math.abs( X[ 1 ] ) ), Math.abs( X[ 3 ] ) ), vmax );
						vcrit = bignum / vmax;
					}
				}

				// Copy vector or Q*x to VL and normalize
				if ( !over ) {
					dcopy( N - ki, WORK, 1, c1 + ki, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 );
					dcopy( N - ki, WORK, 1, c2 + ki, VL, strideVL1, offsetVL + ki * strideVL1 + ( is + 1 ) * strideVL2 );

					emax = ZERO;
					for ( k = ki; k < N; k++ ) {
						emax = maxnum( emax, Math.abs( VL[ offsetVL + k * strideVL1 + is * strideVL2 ] ) +
							Math.abs( VL[ offsetVL + k * strideVL1 + ( is + 1 ) * strideVL2 ] ) );
					}
					remax = ONE / emax;
					dscal( N - ki, remax, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 );
					dscal( N - ki, remax, VL, strideVL1, offsetVL + ki * strideVL1 + ( is + 1 ) * strideVL2 );

					for ( k = 0; k < ki; k++ ) {
						VL[ offsetVL + k * strideVL1 + is * strideVL2 ] = ZERO;
						VL[ offsetVL + k * strideVL1 + ( is + 1 ) * strideVL2 ] = ZERO;
					}
				} else if ( nb === 1 ) {
					// Back-transform
					if ( ki < N - 2 ) {
						dgemv( 'no-transpose', N, N - ki - 2, ONE, VL, strideVL1, strideVL2, offsetVL + ( ki + 2 ) * strideVL2, WORK, 1, c1 + ki + 2, WORK[ c1 + ki ], VL, strideVL1, offsetVL + ki * strideVL2 );
						dgemv( 'no-transpose', N, N - ki - 2, ONE, VL, strideVL1, strideVL2, offsetVL + ( ki + 2 ) * strideVL2, WORK, 1, c2 + ki + 2, WORK[ c2 + ki + 1 ], VL, strideVL1, offsetVL + ( ki + 1 ) * strideVL2 );
					} else {
						dscal( N, WORK[ c1 + ki ], VL, strideVL1, offsetVL + ki * strideVL2 );
						dscal( N, WORK[ c2 + ki + 1 ], VL, strideVL1, offsetVL + ( ki + 1 ) * strideVL2 );
					}

					emax = ZERO;
					for ( k = 0; k < N; k++ ) {
						emax = maxnum( emax, Math.abs( VL[ offsetVL + k * strideVL1 + ki * strideVL2 ] ) +
							Math.abs( VL[ offsetVL + k * strideVL1 + ( ki + 1 ) * strideVL2 ] ) );
					}
					remax = ONE / emax;
					dscal( N, remax, VL, strideVL1, offsetVL + ki * strideVL2 );
					dscal( N, remax, VL, strideVL1, offsetVL + ( ki + 1 ) * strideVL2 );
				} else {
					// Blocked: zero the rest of the vectors and defer their back-transform
					for ( k = 0; k < ki; k++ ) {
						WORK[ c1 + k ] = ZERO;
						WORK[ c2 + k ] = ZERO;
					}
					ISCOMPLEX[ iv ] = ip;
					ISCOMPLEX[ iv + 1 ] = -ip;
					iv += 1;
				}
			}

			if ( nb > 1 ) {
				// Blocked back-transform: once the block of vectors is full, or the last one is in, form VL*WORK with dgemm, normalize, and copy it into VL:
				ki2 = ( ip === 0 ) ? ki : ki + 1;
				if ( iv >= nb - 1 || ki2 === N - 1 ) {
					dgemm( 'no-transpose', 'no-transpose', N, iv, N - ki2 - 1 + iv, ONE, VL, strideVL1, strideVL2, offsetVL + ( ( ki2 + 1 - iv ) * strideVL2 ), WORK, 1, N, offsetWork + ( ki2 + 1 - iv ) + N, ZERO, WORK, 1, N, offsetWork + ( ( nb + 1 ) * N ) );
					remax = ONE; // Reassigned at each block's first column (never the second of a pair)
					for ( k = 1; k <= iv; k++ ) {
						if ( ISCOMPLEX[ k ] === 0 ) {
							ii = idamax( N, WORK, 1, offsetWork + ( ( nb + k ) * N ) );
							remax = ONE / Math.abs( WORK[ offsetWork + ii + ( ( nb + k ) * N ) ] );
						} else if ( ISCOMPLEX[ k ] === 1 ) {
							// First column of a complex pair (the second reuses its remax):
							emax = ZERO;
							for ( ii = 0; ii < N; ii++ ) {
								emax = maxnum( emax, Math.abs( WORK[ offsetWork + ii + ( ( nb + k ) * N ) ] ) + Math.abs( WORK[ offsetWork + ii + ( ( nb + k + 1 ) * N ) ] ) );
							}
							remax = ONE / emax;
						}
						dscal( N, remax, WORK, 1, offsetWork + ( ( nb + k ) * N ) );
					}
					dlacpy( 'all', N, iv, WORK, 1, N, offsetWork + ( ( nb + 1 ) * N ), VL, strideVL1, strideVL2, offsetVL + ( ( ki2 + 1 - iv ) * strideVL2 ) );
					iv = 1;
				} else {
					iv += 1;
				}
			}
			is += 1;
			if ( ip !== 0 ) {
				is += 1;
			}
		}
	}

	return 0;
}


// EXPORTS //

export default dtrevc3;
export { computeOptimalWorkSize };
