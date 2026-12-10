/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, max-lines, no-var */

// MODULES //

import { maxnum } from '../../../util.js';
import dasum from '../../../blas/dasum/lib/base.js';
import daxpy from '../../../blas/daxpy/lib/base.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import dladiv from './../../dladiv/lib/base.js';
import dlaln2 from './../../dlaln2/lib/base.js';
import dlamch from './../../dlamch/lib/base.js';
import dlange from './../../dlange/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

const EPS = dlamch( 'precision' );
const SMLNUM = dlamch( 'safe-minimum' ) / EPS;
const BIGNUM = ONE / SMLNUM;

const D = new Float64Array( 4 );
const V = new Float64Array( 4 );
const DUM = new Float64Array( 1 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const XNORM_OUT = new Float64Array( 1 );
const P_DLAQTR = new Float64Array( 1 );
const Q_DLAQTR = new Float64Array( 1 );


// MAIN //

/**
* Solves a real quasi-triangular system of equations, or a complex
* quasi-triangular system of special form, in real arithmetic.
*
* Solves `op(T)*p = scale*c` (if lreal = true), or
* `op(T + i*B) * (p + i*q) = scale * (c + i*d)` (if lreal = false),
* where T is upper quasi-triangular. When lreal = false, the first
* diagonal block of T must be 1-by-1, and B has the special structure
* described in the LAPACK documentation. Designed for condition number
* estimation in DTRSNA.
*
* @private
* @param {boolean} ltran - if true, solve the transposed system
* @param {boolean} lreal - if true, purely real system; else complex
* @param {NonNegativeInteger} N - order of T (and of T+i*B)
* @param {Float64Array} T - Schur canonical form matrix
* @param {integer} strideT1 - stride of the first dimension of `T`
* @param {integer} strideT2 - stride of the second dimension of `T`
* @param {NonNegativeInteger} offsetT - starting index for `T`
* @param {Float64Array} b - vector forming the top row of B
* @param {integer} strideB - stride length for `b`
* @param {NonNegativeInteger} offsetB - starting index for `b`
* @param {number} w - diagonal element of B (unused if lreal = true)
* @param {Float64Array} scale - output (length-1 array): sCALE is the scale factor
* @param {Float64Array} x - right-hand side on entry, solution on exit (length 2*N for complex, N for real)
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {Float64Array} WORK - workspace of length N
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {integer} status code (0 = success)
*/
function dlaqtr( ltran, lreal, N, T, strideT1, strideT2, offsetT, b, strideB, offsetB, w, scale, x, strideX, offsetX, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const xnormOut = XNORM_OUT;
	const p = P_DLAQTR;
	const q = Q_DLAQTR;
	let scaloc, scaleLocal, xnorm, sminw, jnext, info, xmax, ierr, tjj, tmp, rec;
	let ln2, n1, j1, j2, xj, k, j, i, z;

	const notran = !ltran;
	info = 0;

	if ( N === 0 ) {
		scale[ 0 ] = ONE;
		return 0;
	}

	// Compute ||T||_max, and if complex also include |w| and ||b||_max
	xnorm = dlange( 'max', N, N, T, strideT1, strideT2, offsetT, DUM, 1, 0 );
	if ( !lreal ) {
		// DLANGE( 'M', N, 1, B ) returns NaN when B holds one, and the MAX then drops it (ticket 0167).
		ln2 = dlange( 'max', N, 1, b, strideB, N * strideB, offsetB, DUM, 1, 0 );
		xnorm = maxnum( maxnum( xnorm, Math.abs( w ) ), ln2 );
	}
	const smin = maxnum( SMLNUM, EPS * xnorm );

	// WORK(j) = sum of |T(1:j-1, j)|; plus |B(i)| if complex.
	WORK[ offsetWork ] = ZERO;
	for ( j = 2; j <= N; j++ ) {
		WORK[ offsetWork + ( ( j - 1 ) * strideWork ) ] = dasum( j - 1, T, strideT1, offsetT + ( ( j - 1 ) * strideT2 ) );
	}
	if ( !lreal ) {
		for ( i = 2; i <= N; i++ ) {
			WORK[ offsetWork + ( ( i - 1 ) * strideWork ) ] += Math.abs( b[ offsetB + ( ( i - 1 ) * strideB ) ] );
		}
	}

	const n2 = 2 * N;
	n1 = N;
	if ( !lreal ) {
		n1 = n2;
	}

	k = idamax( n1, x, strideX, offsetX );
	xmax = Math.abs( x[ offsetX + ( k * strideX ) ] );
	scaleLocal = ONE;

	if ( xmax > BIGNUM ) {
		scaleLocal = BIGNUM / xmax;
		dscal( n1, scaleLocal, x, strideX, offsetX );
		xmax = BIGNUM;
	}

	if ( lreal ) {
		if ( notran ) {
			// Solve T*p = scale*c
			jnext = N;
			for ( j = N; j >= 1; j-- ) {
				if ( j > jnext ) {
					continue;
				}
				j1 = j;
				j2 = j;
				jnext = j - 1;
				if ( j > 1 ) {
					if ( T[ offsetT + ( ( j - 1 ) * strideT1 ) + ( ( j - 2 ) * strideT2 ) ] !== ZERO ) {
						j1 = j - 1;
						jnext = j - 2;
					}
				}

				if ( j1 === j2 ) {
					// 1-by-1 diagonal block
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] );
					tjj = Math.abs( T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ] );
					tmp = T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ];
					if ( tjj < smin ) {
						tmp = smin;
						tjj = smin;
						info = 1;
					}
					if ( xj === ZERO ) {
						continue;
					}
					if ( tjj < ONE ) {
						if ( xj > BIGNUM * tjj ) {
							rec = ONE / xj;
							dscal( N, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] /= tmp;
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] );

					if ( xj > ONE ) {
						rec = ONE / xj;
						if ( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ] > ( BIGNUM - xmax ) * rec ) {
							dscal( N, rec, x, strideX, offsetX );
							scaleLocal *= rec;
						}
					}
					if ( j1 > 1 ) {
						daxpy( j1 - 1, -x[ offsetX + ( ( j1 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
						k = idamax( j1 - 1, x, strideX, offsetX );
						xmax = Math.abs( x[ offsetX + ( k * strideX ) ] );
					}
				} else {
					// 2-by-2 diagonal block
					D[ 0 ] = x[ offsetX + ( ( j1 - 1 ) * strideX ) ];
					D[ 1 ] = x[ offsetX + ( ( j2 - 1 ) * strideX ) ];
					ierr = dlaln2( false, 2, 1, smin, ONE, T, strideT1, strideT2, offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ), ONE, ONE, D, 1, 2, 0, ZERO, ZERO, V, 1, 2, 0, scaleOut, xnormOut );
					scaloc = scaleOut[ 0 ];
					if ( ierr !== 0 ) {
						info = 2;
					}
					if ( scaloc !== ONE ) {
						dscal( N, scaloc, x, strideX, offsetX );
						scaleLocal *= scaloc;
					}
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] = V[ 0 ];
					x[ offsetX + ( ( j2 - 1 ) * strideX ) ] = V[ 1 ];

					xj = maxnum( Math.abs( V[ 0 ] ), Math.abs( V[ 1 ] ) );
					if ( xj > ONE ) {
						rec = ONE / xj;
						if ( maxnum( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ], WORK[ offsetWork + ( ( j2 - 1 ) * strideWork ) ] ) > ( BIGNUM - xmax ) * rec ) {
							dscal( N, rec, x, strideX, offsetX );
							scaleLocal *= rec;
						}
					}
					if ( j1 > 1 ) {
						daxpy( j1 - 1, -x[ offsetX + ( ( j1 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
						daxpy( j1 - 1, -x[ offsetX + ( ( j2 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j2 - 1 ) * strideT2 ), x, strideX, offsetX );
						k = idamax( j1 - 1, x, strideX, offsetX );
						xmax = Math.abs( x[ offsetX + ( k * strideX ) ] );
					}
				}
			}
		} else {
			// Solve T^T * p = scale*c
			jnext = 1;
			for ( j = 1; j <= N; j++ ) {
				if ( j < jnext ) {
					continue;
				}
				j1 = j;
				j2 = j;
				jnext = j + 1;
				if ( j < N ) {
					if ( T[ offsetT + ( j * strideT1 ) + ( ( j - 1 ) * strideT2 ) ] !== ZERO ) {
						j2 = j + 1;
						jnext = j + 2;
					}
				}

				if ( j1 === j2 ) {
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] );
					if ( xmax > ONE ) {
						rec = ONE / xmax;
						if ( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ] > ( BIGNUM - xj ) * rec ) {
							dscal( N, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}

					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] -= ddot( j1 - 1, T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );

					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] );
					tjj = Math.abs( T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ] );
					tmp = T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ];
					if ( tjj < smin ) {
						tmp = smin;
						tjj = smin;
						info = 1;
					}
					if ( tjj < ONE ) {
						if ( xj > BIGNUM * tjj ) {
							rec = ONE / xj;
							dscal( N, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] /= tmp;
					xmax = maxnum( xmax, Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) );
				} else {
					xj = maxnum( Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ), Math.abs( x[ offsetX + ( ( j2 - 1 ) * strideX ) ] ) );
					if ( xmax > ONE ) {
						rec = ONE / xmax;
						if ( maxnum( WORK[ offsetWork + ( ( j2 - 1 ) * strideWork ) ], WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ] ) > ( BIGNUM - xj ) * rec ) {
							dscal( N, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}

					D[ 0 ] = x[ offsetX + ( ( j1 - 1 ) * strideX ) ] - ddot( j1 - 1, T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
					D[ 1 ] = x[ offsetX + ( ( j2 - 1 ) * strideX ) ] - ddot( j1 - 1, T, strideT1, offsetT + ( ( j2 - 1 ) * strideT2 ), x, strideX, offsetX );

					ierr = dlaln2( true, 2, 1, smin, ONE, T, strideT1, strideT2, offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ), ONE, ONE, D, 1, 2, 0, ZERO, ZERO, V, 1, 2, 0, scaleOut, xnormOut );
					scaloc = scaleOut[ 0 ];
					if ( ierr !== 0 ) {
						info = 2;
					}
					if ( scaloc !== ONE ) {
						dscal( N, scaloc, x, strideX, offsetX );
						scaleLocal *= scaloc;
					}
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] = V[ 0 ];
					x[ offsetX + ( ( j2 - 1 ) * strideX ) ] = V[ 1 ];
					xmax = maxnum( maxnum( Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ), Math.abs( x[ offsetX + ( ( j2 - 1 ) * strideX ) ] ) ), xmax );
				}
			}
		}
	} else {
		// Complex case
		sminw = maxnum( EPS * Math.abs( w ), smin );
		if ( notran ) {
			// Solve (T + i*B) * (p + i*q) = c + i*d
			jnext = N;
			for ( j = N; j >= 1; j-- ) {
				if ( j > jnext ) {
					continue;
				}
				j1 = j;
				j2 = j;
				jnext = j - 1;
				if ( j > 1 ) {
					if ( T[ offsetT + ( ( j - 1 ) * strideT1 ) + ( ( j - 2 ) * strideT2 ) ] !== ZERO ) {
						j1 = j - 1;
						jnext = j - 2;
					}
				}

				if ( j1 === j2 ) {
					z = w;
					if ( j1 === 1 ) {
						z = b[ offsetB ];
					}
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] );
					tjj = Math.abs( T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ] ) + Math.abs( z );
					tmp = T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ];
					if ( tjj < sminw ) {
						tmp = sminw;
						tjj = sminw;
						info = 1;
					}
					if ( xj === ZERO ) {
						continue;
					}
					if ( tjj < ONE ) {
						if ( xj > BIGNUM * tjj ) {
							rec = ONE / xj;
							dscal( n2, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}
					dladiv( x[ offsetX + ( ( j1 - 1 ) * strideX ) ], x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ], tmp, z, p, q );
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] = p[ 0 ];
					x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] = q[ 0 ];
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] );

					if ( xj > ONE ) {
						rec = ONE / xj;
						if ( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ] > ( BIGNUM - xmax ) * rec ) {
							dscal( n2, rec, x, strideX, offsetX );
							scaleLocal *= rec;
						}
					}

					if ( j1 > 1 ) {
						daxpy( j1 - 1, -x[ offsetX + ( ( j1 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
						daxpy( j1 - 1, -x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX + ( N * strideX ) );

						x[ offsetX ] += b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ];
						x[ offsetX + ( N * strideX ) ] -= b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX + ( ( j1 - 1 ) * strideX ) ];

						xmax = ZERO;
						for ( k = 1; k <= j1 - 1; k++ ) {
							xmax = maxnum( xmax, Math.abs( x[ offsetX + ( ( k - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( k + N - 1 ) * strideX ) ] ) );
						}
					}
				} else {
					D[ 0 ] = x[ offsetX + ( ( j1 - 1 ) * strideX ) ];
					D[ 1 ] = x[ offsetX + ( ( j2 - 1 ) * strideX ) ];
					D[ 2 ] = x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ];
					D[ 3 ] = x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ];
					ierr = dlaln2( false, 2, 2, sminw, ONE, T, strideT1, strideT2, offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ), ONE, ONE, D, 1, 2, 0, ZERO, -w, V, 1, 2, 0, scaleOut, xnormOut );
					scaloc = scaleOut[ 0 ];
					if ( ierr !== 0 ) {
						info = 2;
					}
					if ( scaloc !== ONE ) {
						dscal( 2 * N, scaloc, x, strideX, offsetX );
						scaleLocal *= scaloc;
					}
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] = V[ 0 ];
					x[ offsetX + ( ( j2 - 1 ) * strideX ) ] = V[ 1 ];
					x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] = V[ 2 ];
					x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ] = V[ 3 ];

					xj = maxnum( Math.abs( V[ 0 ] ) + Math.abs( V[ 2 ] ), Math.abs( V[ 1 ] ) + Math.abs( V[ 3 ] ) );
					if ( xj > ONE ) {
						rec = ONE / xj;
						if ( maxnum( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ], WORK[ offsetWork + ( ( j2 - 1 ) * strideWork ) ] ) > ( BIGNUM - xmax ) * rec ) {
							dscal( n2, rec, x, strideX, offsetX );
							scaleLocal *= rec;
						}
					}

					if ( j1 > 1 ) {
						daxpy( j1 - 1, -x[ offsetX + ( ( j1 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
						daxpy( j1 - 1, -x[ offsetX + ( ( j2 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j2 - 1 ) * strideT2 ), x, strideX, offsetX );

						daxpy( j1 - 1, -x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX + ( N * strideX ) );
						daxpy( j1 - 1, -x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ], T, strideT1, offsetT + ( ( j2 - 1 ) * strideT2 ), x, strideX, offsetX + ( N * strideX ) );

						// Left to right, as the reference: ( X(1) + B(J1)*X(N+J1) ) + B(J2)*X(N+J2).
						x[ offsetX ] = x[ offsetX ] + ( b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] ) + ( b[ offsetB + ( ( j2 - 1 ) * strideB ) ] * x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ] );
						x[ offsetX + ( N * strideX ) ] = x[ offsetX + ( N * strideX ) ] - ( b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) - ( b[ offsetB + ( ( j2 - 1 ) * strideB ) ] * x[ offsetX + ( ( j2 - 1 ) * strideX ) ] );

						xmax = ZERO;
						for ( k = 1; k <= j1 - 1; k++ ) {
							xmax = maxnum( Math.abs( x[ offsetX + ( ( k - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( k + N - 1 ) * strideX ) ] ), xmax );
						}
					}
				}
			}
		} else {
			// Solve (T + i*B)^T * (p + i*q) = c + i*d
			jnext = 1;
			for ( j = 1; j <= N; j++ ) {
				if ( j < jnext ) {
					continue;
				}
				j1 = j;
				j2 = j;
				jnext = j + 1;
				if ( j < N ) {
					if ( T[ offsetT + ( j * strideT1 ) + ( ( j - 1 ) * strideT2 ) ] !== ZERO ) {
						j2 = j + 1;
						jnext = j + 2;
					}
				}

				if ( j1 === j2 ) {
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( j1 + N - 1 ) * strideX ) ] );
					if ( xmax > ONE ) {
						rec = ONE / xmax;
						if ( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ] > ( BIGNUM - xj ) * rec ) {
							dscal( n2, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}

					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] -= ddot( j1 - 1, T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
					x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] -= ddot( j1 - 1, T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX + ( N * strideX ) );
					if ( j1 > 1 ) {
						x[ offsetX + ( ( j1 - 1 ) * strideX ) ] -= b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX + ( N * strideX ) ];
						x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] += b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX ];
					}
					xj = Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( j1 + N - 1 ) * strideX ) ] );

					z = w;
					if ( j1 === 1 ) {
						z = b[ offsetB ];
					}

					tjj = Math.abs( T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ] ) + Math.abs( z );
					tmp = T[ offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ) ];
					if ( tjj < sminw ) {
						tmp = sminw;
						tjj = sminw;
						info = 1;
					}
					if ( tjj < ONE ) {
						if ( xj > BIGNUM * tjj ) {
							rec = ONE / xj;
							dscal( n2, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}
					dladiv( x[ offsetX + ( ( j1 - 1 ) * strideX ) ], x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ], tmp, -z, p, q );
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] = p[ 0 ];
					x[ offsetX + ( ( j1 + N - 1 ) * strideX ) ] = q[ 0 ];
					xmax = maxnum( Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( j1 + N - 1 ) * strideX ) ] ), xmax );
				} else {
					xj = maxnum( Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] ), Math.abs( x[ offsetX + ( ( j2 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ] ) );
					if ( xmax > ONE ) {
						rec = ONE / xmax;
						if ( maxnum( WORK[ offsetWork + ( ( j1 - 1 ) * strideWork ) ], WORK[ offsetWork + ( ( j2 - 1 ) * strideWork ) ] ) > ( BIGNUM - xj ) / xmax ) {
							dscal( n2, rec, x, strideX, offsetX );
							scaleLocal *= rec;
							xmax *= rec;
						}
					}

					D[ 0 ] = x[ offsetX + ( ( j1 - 1 ) * strideX ) ] - ddot( j1 - 1, T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX );
					D[ 1 ] = x[ offsetX + ( ( j2 - 1 ) * strideX ) ] - ddot( j1 - 1, T, strideT1, offsetT + ( ( j2 - 1 ) * strideT2 ), x, strideX, offsetX );
					D[ 2 ] = x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] - ddot( j1 - 1, T, strideT1, offsetT + ( ( j1 - 1 ) * strideT2 ), x, strideX, offsetX + ( N * strideX ) );
					D[ 3 ] = x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ] - ddot( j1 - 1, T, strideT1, offsetT + ( ( j2 - 1 ) * strideT2 ), x, strideX, offsetX + ( N * strideX ) );
					D[ 0 ] -= b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX + ( N * strideX ) ];
					D[ 1 ] -= b[ offsetB + ( ( j2 - 1 ) * strideB ) ] * x[ offsetX + ( N * strideX ) ];
					D[ 2 ] += b[ offsetB + ( ( j1 - 1 ) * strideB ) ] * x[ offsetX ];
					D[ 3 ] += b[ offsetB + ( ( j2 - 1 ) * strideB ) ] * x[ offsetX ];

					ierr = dlaln2( true, 2, 2, sminw, ONE, T, strideT1, strideT2, offsetT + ( ( j1 - 1 ) * strideT1 ) + ( ( j1 - 1 ) * strideT2 ), ONE, ONE, D, 1, 2, 0, ZERO, w, V, 1, 2, 0, scaleOut, xnormOut );
					scaloc = scaleOut[ 0 ];
					if ( ierr !== 0 ) {
						info = 2;
					}
					if ( scaloc !== ONE ) {
						dscal( n2, scaloc, x, strideX, offsetX );
						scaleLocal *= scaloc;
					}
					x[ offsetX + ( ( j1 - 1 ) * strideX ) ] = V[ 0 ];
					x[ offsetX + ( ( j2 - 1 ) * strideX ) ] = V[ 1 ];
					x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] = V[ 2 ];
					x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ] = V[ 3 ];
					xmax = maxnum( maxnum( Math.abs( x[ offsetX + ( ( j1 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( N + j1 - 1 ) * strideX ) ] ), Math.abs( x[ offsetX + ( ( j2 - 1 ) * strideX ) ] ) + Math.abs( x[ offsetX + ( ( N + j2 - 1 ) * strideX ) ] ) ), xmax );
				}
			}
		}
	}

	scale[ 0 ] = scaleLocal;
	return info;
}


// EXPORTS //

export default dlaqtr;
