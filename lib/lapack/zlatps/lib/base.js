/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, no-mixed-operators, max-lines-per-function, max-lines, camelcase */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dzasum from '../../../blas/dzasum/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import { zdotuAssign } from '../../../blas/zdotu/lib/base.js';
import ztpsv from '../../../blas/ztpsv/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import zladiv from '../../zladiv/lib/base.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const ZERO = 0.0;
const HALF = 0.5;
const ONE = 1.0;
const TWO = 2.0;

// Machine constants (Fortran: SMLNUM = DLAMCH('Safe minimum') / DLAMCH('Precision')):
const SMLNUM = dlamch( 'safe-minimum' ) / dlamch( 'precision' );
const BIGNUM = ONE / SMLNUM;

// Scratch Complex128Array buffers for zladiv calls:
const ZLADIV_X = new Complex128Array( 1 );
const ZLADIV_Y = new Complex128Array( 1 );
const ZLADIV_OUT = new Complex128Array( 1 );
const ZLADIV_Xv = reinterpret( ZLADIV_X, 0 );
const ZLADIV_Yv = reinterpret( ZLADIV_Y, 0 );
const ZLADIV_OUTv = reinterpret( ZLADIV_OUT, 0 );


// FUNCTIONS //

/**
* CABS1: |re(z)| + |im(z)|.
*
* @private
* @param {Float64Array} v - Float64 view
* @param {integer} idx - index of real part
* @returns {number} CABS1 value
*/
function cabs1( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}

/**
* CABS2: |re(z)/2| + |im(z)/2| (avoids overflow).
*
* @private
* @param {Float64Array} v - Float64 view
* @param {integer} idx - index of real part
* @returns {number} CABS2 value
*/
function cabs2( v, idx ) {
	return Math.abs( v[ idx ] * HALF ) + Math.abs( v[ idx + 1 ] * HALF );
}

/**
* Computes the off-diagonal sum for transpose/conjugate-transpose cases in packed storage.
*
* @private
* @param {Float64Array} av - Float64 view of AP
* @param {Float64Array} xv - Float64 view of x
* @param {integer} sap - Float64 stride for AP
* @param {integer} ox - Float64 offset for x
* @param {integer} sx - Float64 stride for x
* @param {integer} ip - Float64 index of current diagonal
* @param {integer} j - current column index (0-based)
* @param {integer} N - matrix order
* @param {number} uscalRe - real part of uscal
* @param {number} uscalIm - imaginary part of uscal
* @param {number} tscal - scaling factor
* @param {boolean} upper - whether matrix is upper triangular
* @param {boolean} conjugate - whether to conjugate
* @param {Complex128Array} AP - packed matrix
* @param {Complex128Array} x - vector
* @param {integer} strideAP - complex stride for AP
* @param {integer} strideX - complex stride for x
* @param {integer} offsetAP - complex offset for AP
* @param {integer} offsetX - complex offset for x
* @param {Array<number>} out - output array for real and imaginary parts
* @returns {Array<number>} output array
*/
function computeTransposeSum( av, xv, sap, ox, sx, ip, j, N, uscalRe, uscalIm, tscal, upper, conjugate, AP, x, strideAP, strideX, offsetAP, offsetX, out ) { // eslint-disable-line max-params
	
	let csumjR = ZERO;
	let csumjI = ZERO;
	let ar, ai, xr, xi, ur, ui, i;

	if ( uscalRe === ONE && uscalIm === ZERO ) {
		// Use BLAS dot product
		if ( conjugate ) {
			if ( upper ) {
				if ( j > 0 ) {
					// AP column j starts at ip - j (in complex elements, 0-based)
					zdotcAssign( j, AP, strideAP, ( ip / 2 ) - ( j * strideAP ), x, strideX, offsetX, DOT, 0 );
					csumjR = DOT[ 0 ];
					csumjI = DOT[ 1 ];
				}
			} else if ( j < N - 1 ) {
				zdotcAssign( N - j - 1, AP, strideAP, ( ip / 2 ) + strideAP, x, strideX, offsetX + ( ( j + 1 ) * strideX ), DOT, 0 );
				csumjR = DOT[ 0 ];
				csumjI = DOT[ 1 ];
			}
		} else if ( upper ) {
			if ( j > 0 ) {
				zdotuAssign( j, AP, strideAP, ( ip / 2 ) - ( j * strideAP ), x, strideX, offsetX, DOT, 0 );
				csumjR = DOT[ 0 ];
				csumjI = DOT[ 1 ];
			}
		} else if ( j < N - 1 ) {
			zdotuAssign( N - j - 1, AP, strideAP, ( ip / 2 ) + strideAP, x, strideX, offsetX + ( ( j + 1 ) * strideX ), DOT, 0 );
			csumjR = DOT[ 0 ];
			csumjI = DOT[ 1 ];
		}
	} else if ( upper ) {
		// Scale each term individually
		for ( i = 0; i < j; i++ ) {
			ar = av[ ip - ( ( j - i ) * sap ) ];
			ai = ( conjugate ) ? -av[ ip - ( ( j - i ) * sap ) + 1 ] : av[ ip - ( ( j - i ) * sap ) + 1 ];
			ur = ( ar * uscalRe ) - ( ai * uscalIm );
			ui = ( ar * uscalIm ) + ( ai * uscalRe );
			xr = xv[ ox + ( i * sx ) ];
			xi = xv[ ox + ( i * sx ) + 1 ];
			csumjR += ( ur * xr ) - ( ui * xi );
			csumjI += ( ur * xi ) + ( ui * xr );
		}
	} else if ( j < N - 1 ) {
		for ( i = 1; i <= N - j - 1; i++ ) {
			ar = av[ ip + ( i * sap ) ];
			ai = ( conjugate ) ? -av[ ip + ( i * sap ) + 1 ] : av[ ip + ( i * sap ) + 1 ];
			ur = ( ar * uscalRe ) - ( ai * uscalIm );
			ui = ( ar * uscalIm ) + ( ai * uscalRe );
			xr = xv[ ox + ( ( j + i ) * sx ) ];
			xi = xv[ ox + ( ( j + i ) * sx ) + 1 ];
			csumjR += ( ur * xr ) - ( ui * xi );
			csumjI += ( ur * xi ) + ( ui * xr );
		}
	}

	out[ 0 ] = csumjR;
	out[ 1 ] = csumjI;
	return out;
}


// MAIN //

/**
* Solves a complex triangular system with scaling to prevent overflow
* where the matrix is in packed storage.
*
* Solves one of:
*   A·x = s·b   (trans = 'no-transpose')
*   Aᵀ·x = s·b (trans = 'transpose')
*   Aᴴ·x = s·b (trans = 'conjugate-transpose')
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {('no'|'yes')} normin - `'yes'` if CNORM contains column norms on input, `'no'` to compute them
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} AP - packed triangular matrix
* @param {integer} strideAP - stride for AP (complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for AP (complex elements)
* @param {Complex128Array} x - in/out right-hand side vector of length N
* @param {integer} strideX - stride for x (complex elements)
* @param {NonNegativeInteger} offsetX - starting index for x (complex elements)
* @param {Float64Array} scale - output: scale[0] is the scale factor s
* @param {Float64Array} CNORM - in/out column norm array of length N
* @param {integer} strideCNORM - stride for CNORM
* @param {NonNegativeInteger} offsetCNORM - starting index for CNORM
* @returns {integer} info - 0 if successful
*/
function zlatps( uplo, trans, diag, normin, N, AP, strideAP, offsetAP, x, strideX, offsetX, scale, CNORM, strideCNORM, offsetCNORM ) {
	let uscal_re, uscal_im, tjjs_re = NaN, tjjs_im = NaN, jfirst, tscal, jlast, xbnd, xmax;
	let grow, jinc, jlen, rec, tjj, xj, ip, jr, ji, j, i;

	const sap = strideAP * 2;
	const sc = strideCNORM;

	const upper = ( uplo === 'upper' );
	const notran = ( trans === 'no-transpose' );
	const nounit = ( diag === 'non-unit' );

	scale[ 0 ] = ONE;
	if ( N === 0 ) {
		return 0;
	}

	const av = reinterpret( AP, 0 );
	const xv = reinterpret( x, 0 );
	const sx = strideX * 2;
	const ox = offsetX * 2;
	const csumj = [ ZERO, ZERO ];

	// Compute column norms if not provided
	if ( normin === 'no' ) {
		if ( upper ) {
			// Upper packed: column j has j elements above diagonal
			// Column j starts at position j*(j+1)/2 in packed (0-based complex elements)
			// `ipk` is the PURE packed index (complex elements) of the first
			// off-diagonal element of column j; physical offset scales by strideAP.
			ip = 0;
			for ( j = 0; j < N; j++ ) {
				CNORM[ offsetCNORM + ( j * sc ) ] = dzasum( j, AP, strideAP, offsetAP + ( ip * strideAP ) );
				ip += ( j + 1 );
			}
		} else {
			// Lower packed: column j has N-j-1 elements below diagonal
			ip = 0; // pure packed index of the diagonal of column j
			for ( j = 0; j < N - 1; j++ ) {
				CNORM[ offsetCNORM + ( j * sc ) ] = dzasum( N - j - 1, AP, strideAP, offsetAP + ( ( ip + 1 ) * strideAP ) );
				ip += ( N - j );
			}
			CNORM[ offsetCNORM + ( ( N - 1 ) * sc ) ] = ZERO;
		}
	}

	// Scale CNORM if overflow would occur
	const imax = idamax( N, CNORM, sc, offsetCNORM );
	const tmax = CNORM[ offsetCNORM + ( imax * sc ) ];
	if ( tmax <= BIGNUM * HALF ) {
		tscal = ONE;
	} else {
		tscal = HALF / ( SMLNUM * tmax );
		dscal( N, tscal, CNORM, sc, offsetCNORM );
	}

	// Find max |x_j|
	xmax = ZERO;
	for ( j = 0; j < N; j++ ) {
		xmax = maxnum( xmax, cabs2( xv, ox + ( j * sx ) ) );
	}
	xbnd = xmax;

	if ( notran ) {
		// No transpose
		if ( upper ) {
			jfirst = N - 1;
			jlast = -1;
			jinc = -1;
		} else {
			jfirst = 0;
			jlast = N;
			jinc = 1;
		}

		if ( tscal !== ONE ) {
			grow = ZERO;
		} else if ( nounit ) {
			grow = HALF / maxnum( xbnd, SMLNUM );
			xbnd = grow;

			// ip points to diagonal of column jfirst in packed storage (0-based, Float64)

			// Fortran: IP = JFIRST*(JFIRST+1)/2 (1-based complex)

			// JS 0-based complex: jfirst*(jfirst+1)/2, then *2 for Float64
			ip = ( offsetAP + ( ( ( ( jfirst * ( jfirst + 1 ) ) / 2 ) + jfirst ) * strideAP ) ) * 2;
			jlen = N;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				tjj = cabs1( av, ip );
				if ( tjj >= SMLNUM ) {
					xbnd = minnum( xbnd, minnum( ONE, tjj ) * grow );
				} else {
					// M(j) could overflow, set XBND to 0.
					xbnd = ZERO;
				}
				if ( tjj + CNORM[ offsetCNORM + ( j * sc ) ] >= SMLNUM ) {
					grow *= ( tjj / ( tjj + CNORM[ offsetCNORM + ( j * sc ) ] ) );
				} else {
					grow = ZERO;
				}
				if ( upper ) {
					// Move to previous diagonal: ip -= jlen * sap_complex
					ip -= jlen * sap;
				} else {
					// Move to next diagonal: ip += (jlen) * sap_complex ... but jlen changes
					ip += jlen * sap;
				}
				jlen -= 1;
			}
			// Fortran leaves this loop early with `GO TO 60`, which jumps past
			// `GROW = XBND`; apply it only when the loop ran to completion.
			if ( j === jlast ) {
				grow = xbnd;
			}
		} else {
			grow = minnum( ONE, HALF / maxnum( xbnd, SMLNUM ) );
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				grow *= ( ONE / ( ONE + CNORM[ offsetCNORM + ( j * sc ) ] ) );
			}
		}
	} else {
		// Transpose or conjugate transpose
		if ( upper ) {
			jfirst = 0;
			jlast = N;
			jinc = 1;
		} else {
			jfirst = N - 1;
			jlast = -1;
			jinc = -1;
		}

		if ( tscal !== ONE ) {
			grow = ZERO;
		} else if ( nounit ) {
			grow = HALF / maxnum( xbnd, SMLNUM );
			xbnd = grow;

			// ip points to diagonal of column jfirst
			ip = ( offsetAP + ( ( ( ( jfirst * ( jfirst + 1 ) ) / 2 ) + jfirst ) * strideAP ) ) * 2;
			jlen = 1;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				xj = ONE + CNORM[ offsetCNORM + ( j * sc ) ];
				grow = minnum( grow, xbnd / xj );
				tjj = cabs1( av, ip );
				if ( tjj >= SMLNUM ) {
					if ( xj > tjj ) {
						xbnd *= ( tjj / xj );
					}
				} else {
					// M(j) could overflow, set XBND to 0.
					xbnd = ZERO;
				}
				jlen += 1;
				if ( upper ) {
					ip += jlen * sap;
				} else {
					ip -= jlen * sap;
				}
			}
			grow = minnum( grow, xbnd );
		} else {
			grow = minnum( ONE, HALF / maxnum( xbnd, SMLNUM ) );
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				xj = ONE + CNORM[ offsetCNORM + ( j * sc ) ];
				grow /= xj;
			}
		}
	}

	if ( ( grow * tscal ) > SMLNUM ) {
		// Use fast path: ztpsv
		ztpsv( uplo, trans, diag, N, AP, strideAP, offsetAP, x, strideX, offsetX );
	} else {
		// Careful solve with scaling
		if ( xmax > BIGNUM * HALF ) {
			scale[ 0 ] = ( BIGNUM * HALF ) / xmax;
			zdscal( N, scale[ 0 ], x, strideX, offsetX );
			xmax = BIGNUM;
		} else {
			xmax *= TWO;
		}

		if ( notran ) {
			// Solve A*x = b (no transpose) with packed storage
			// ip tracks the Float64 index of diagonal element A(j,j) in packed array
			// Fortran: IP = JFIRST*(JFIRST+1)/2 (works for both upper/lower when JFIRST=1 or N)
			ip = ( offsetAP + ( ( ( ( jfirst * ( jfirst + 1 ) ) / 2 ) + jfirst ) * strideAP ) ) * 2;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + ( j * sx );
				ji = jr + 1;
				xj = cabs1( xv, jr );

				if ( nounit ) {
					tjjs_re = mixed.rmulRe( tscal, av[ ip ], av[ ip + 1 ] );
					tjjs_im = mixed.rmulIm( tscal, av[ ip ], av[ ip + 1 ] );
				} else {
					tjjs_re = tscal;
					tjjs_im = ZERO;
					if ( tscal === ONE ) {
						// Unit diagonal: skip division (Fortran label 110)
						xj = cabs1( xv, jr );
						if ( xj > ONE ) {
							rec = ONE / xj;
							if ( CNORM[ offsetCNORM + ( j * sc ) ] > ( BIGNUM - xmax ) * rec ) {
								rec *= HALF;
								zdscal( N, rec, x, strideX, offsetX );
								scale[ 0 ] *= rec;
							}
						} else if ( xj * CNORM[ offsetCNORM + ( j * sc ) ] > ( BIGNUM - xmax ) ) {
							zdscal( N, HALF, x, strideX, offsetX );
							scale[ 0 ] *= HALF;
						}

						if ( upper ) {
							if ( j > 0 ) {
								// Update x(0..j-1): packed column j has off-diag elements at ip - sap, ip - 2*sap, ...
								SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
								SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
								zaxpy( j, SCALAR, AP, strideAP, ( ip / 2 ) - ( j * strideAP ), x, strideX, offsetX );
								i = izamax( j, x, strideX, offsetX );
								xmax = cabs1( xv, ox + ( i * sx ) );
							}
						} else if ( j < N - 1 ) {
							SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
							SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
							zaxpy( N - j - 1, SCALAR, AP, strideAP, ( ip / 2 ) + strideAP, x, strideX, offsetX + ( ( j + 1 ) * strideX ) );
							i = j + 1 + izamax( N - j - 1, x, strideX, offsetX + ( ( j + 1 ) * strideX ) );
							xmax = cabs1( xv, ox + ( i * sx ) );
						}

						// Update ip for next column (Fortran: upper IP-=J, lower IP+=N-J+1; J is 1-based)
						if ( upper ) {
							ip -= ( j + 1 ) * sap;
						} else {
							ip += ( N - j ) * sap;
						}
						continue;
					}
				}

				tjj = Math.abs( tjjs_re ) + Math.abs( tjjs_im );
				if ( tjj > SMLNUM ) {
					if ( tjj < ONE ) {
						if ( xj > tjj * BIGNUM ) {
							rec = ONE / xj;
							zdscal( N, rec, x, strideX, offsetX );
							scale[ 0 ] *= rec;
							xmax *= rec;
						}
					}
					ZLADIV_Xv[ 0 ] = xv[ jr ];
					ZLADIV_Xv[ 1 ] = xv[ ji ];
					ZLADIV_Yv[ 0 ] = tjjs_re;
					ZLADIV_Yv[ 1 ] = tjjs_im;
					zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
					xv[ jr ] = ZLADIV_OUTv[ 0 ];
					xv[ ji ] = ZLADIV_OUTv[ 1 ];
					xj = cabs1( xv, jr );
				} else if ( tjj > ZERO ) {
					if ( xj > tjj * BIGNUM ) {
						rec = ( tjj * BIGNUM ) / xj;
						if ( CNORM[ offsetCNORM + ( j * sc ) ] > ONE ) {
							rec /= CNORM[ offsetCNORM + ( j * sc ) ];
						}
						zdscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
						xmax *= rec;
					}
					ZLADIV_Xv[ 0 ] = xv[ jr ];
					ZLADIV_Xv[ 1 ] = xv[ ji ];
					ZLADIV_Yv[ 0 ] = tjjs_re;
					ZLADIV_Yv[ 1 ] = tjjs_im;
					zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
					xv[ jr ] = ZLADIV_OUTv[ 0 ];
					xv[ ji ] = ZLADIV_OUTv[ 1 ];
					xj = cabs1( xv, jr );
				} else {
					// Singular
					for ( i = 0; i < N; i++ ) {
						xv[ ox + ( i * sx ) ] = ZERO;
						xv[ ox + ( i * sx ) + 1 ] = ZERO;
					}
					xv[ jr ] = ONE;
					xv[ ji ] = ZERO;
					xj = ONE;
					scale[ 0 ] = ZERO;
					xmax = ZERO;
				}

				// Update off-diagonal
				if ( xj > ONE ) {
					rec = ONE / xj;
					if ( CNORM[ offsetCNORM + ( j * sc ) ] > ( BIGNUM - xmax ) * rec ) {
						rec *= HALF;
						zdscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
					}
				} else if ( xj * CNORM[ offsetCNORM + ( j * sc ) ] > ( BIGNUM - xmax ) ) {
					zdscal( N, HALF, x, strideX, offsetX );
					scale[ 0 ] *= HALF;
				}

				if ( upper ) {
					if ( j > 0 ) {
						SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
						SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
						zaxpy( j, SCALAR, AP, strideAP, ( ip / 2 ) - ( j * strideAP ), x, strideX, offsetX );
						i = izamax( j, x, strideX, offsetX );
						xmax = cabs1( xv, ox + ( i * sx ) );
					}
				} else if ( j < N - 1 ) {
					SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
					SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
					zaxpy( N - j - 1, SCALAR, AP, strideAP, ( ip / 2 ) + strideAP, x, strideX, offsetX + ( ( j + 1 ) * strideX ) );
					i = j + 1 + izamax( N - j - 1, x, strideX, offsetX + ( ( j + 1 ) * strideX ) );
					xmax = cabs1( xv, ox + ( i * sx ) );
				}

				// Update ip for next column (Fortran: upper IP-=J, lower IP+=N-J+1; J is 1-based)
				if ( upper ) {
					ip -= ( j + 1 ) * sap;
				} else {
					ip += ( N - j ) * sap;
				}
			}
		} else if ( trans === 'transpose' ) {
			// Solve A^T*x = b (transpose, non-conjugate)
			// ip tracks the Float64 index of diagonal element A(j,j)
			// Fortran: IP = JFIRST*(JFIRST+1)/2 (works for both upper/lower)
			ip = ( offsetAP + ( ( ( ( jfirst * ( jfirst + 1 ) ) / 2 ) + jfirst ) * strideAP ) ) * 2;
			jlen = 1;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + ( j * sx );
				ji = jr + 1;
				xj = cabs1( xv, jr );
				uscal_re = tscal;
				uscal_im = ZERO;
				rec = ONE / maxnum( xmax, ONE );

				if ( CNORM[ offsetCNORM + ( j * sc ) ] > ( BIGNUM - xj ) * rec ) {
					rec *= HALF;
					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ ip ], av[ ip + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ ip ], av[ ip + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
					}
					tjj = Math.abs( tjjs_re ) + Math.abs( tjjs_im );
					if ( tjj > ONE ) {
						rec = minnum( ONE, rec * tjj );
						ZLADIV_Xv[ 0 ] = uscal_re;
						ZLADIV_Xv[ 1 ] = uscal_im;
						ZLADIV_Yv[ 0 ] = tjjs_re;
						ZLADIV_Yv[ 1 ] = tjjs_im;
						zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
						uscal_re = ZLADIV_OUTv[ 0 ];
						uscal_im = ZLADIV_OUTv[ 1 ];
					}
					if ( rec < ONE ) {
						zdscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
						xmax *= rec;
					}
				}

				computeTransposeSum( av, xv, sap, ox, sx, ip, j, N, uscal_re, uscal_im, tscal, upper, false, AP, x, strideAP, strideX, offsetAP, offsetX, csumj );

				if ( uscal_re === tscal && uscal_im === ZERO ) {
					xv[ jr ] -= csumj[ 0 ];
					xv[ ji ] -= csumj[ 1 ];
					xj = cabs1( xv, jr );

					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ ip ], av[ ip + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ ip ], av[ ip + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
						if ( tscal === ONE ) {
							xmax = maxnum( xmax, cabs1( xv, jr ) );
							jlen += 1;
							if ( upper ) {
								ip += jlen * sap;
							} else {
								ip -= jlen * sap;
							}
							continue;
						}
					}

					tjj = Math.abs( tjjs_re ) + Math.abs( tjjs_im );
					if ( tjj > SMLNUM ) {
						if ( tjj < ONE ) {
							if ( xj > tjj * BIGNUM ) {
								rec = ONE / xj;
								zdscal( N, rec, x, strideX, offsetX );
								scale[ 0 ] *= rec;
								xmax *= rec;
							}
						}
						ZLADIV_Xv[ 0 ] = xv[ jr ];
						ZLADIV_Xv[ 1 ] = xv[ ji ];
						ZLADIV_Yv[ 0 ] = tjjs_re;
						ZLADIV_Yv[ 1 ] = tjjs_im;
						zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
						xv[ jr ] = ZLADIV_OUTv[ 0 ];
						xv[ ji ] = ZLADIV_OUTv[ 1 ];
					} else if ( tjj > ZERO ) {
						if ( xj > tjj * BIGNUM ) {
							rec = ( tjj * BIGNUM ) / xj;
							zdscal( N, rec, x, strideX, offsetX );
							scale[ 0 ] *= rec;
							xmax *= rec;
						}
						ZLADIV_Xv[ 0 ] = xv[ jr ];
						ZLADIV_Xv[ 1 ] = xv[ ji ];
						ZLADIV_Yv[ 0 ] = tjjs_re;
						ZLADIV_Yv[ 1 ] = tjjs_im;
						zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
						xv[ jr ] = ZLADIV_OUTv[ 0 ];
						xv[ ji ] = ZLADIV_OUTv[ 1 ];
					} else {
						for ( i = 0; i < N; i++ ) {
							xv[ ox + ( i * sx ) ] = ZERO;
							xv[ ox + ( i * sx ) + 1 ] = ZERO;
						}
						xv[ jr ] = ONE;
						xv[ ji ] = ZERO;
						scale[ 0 ] = ZERO;
						xmax = ZERO;
					}
				} else {
					ZLADIV_Xv[ 0 ] = xv[ jr ];
					ZLADIV_Xv[ 1 ] = xv[ ji ];
					ZLADIV_Yv[ 0 ] = tjjs_re;
					ZLADIV_Yv[ 1 ] = tjjs_im;
					zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
					xv[ jr ] = ZLADIV_OUTv[ 0 ] - csumj[ 0 ];
					xv[ ji ] = ZLADIV_OUTv[ 1 ] - csumj[ 1 ];
				}
				xmax = maxnum( xmax, cabs1( xv, jr ) );
				jlen += 1;
				if ( upper ) {
					ip += jlen * sap;
				} else {
					ip -= jlen * sap;
				}
			}
		} else {
			// Solve A^H*x = b (conjugate transpose)
			// Fortran: IP = JFIRST*(JFIRST+1)/2 (works for both upper/lower)
			ip = ( offsetAP + ( ( ( ( jfirst * ( jfirst + 1 ) ) / 2 ) + jfirst ) * strideAP ) ) * 2;
			jlen = 1;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + ( j * sx );
				ji = jr + 1;
				xj = cabs1( xv, jr );
				uscal_re = tscal;
				uscal_im = ZERO;
				rec = ONE / maxnum( xmax, ONE );

				if ( CNORM[ offsetCNORM + ( j * sc ) ] > ( BIGNUM - xj ) * rec ) {
					rec *= HALF;
					if ( nounit ) {
						// Tjjs = conj(AP(j,j)) * tscal
						tjjs_re = mixed.rmulRe( tscal, av[ ip ], -av[ ip + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ ip ], -av[ ip + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
					}
					tjj = Math.abs( tjjs_re ) + Math.abs( tjjs_im );
					if ( tjj > ONE ) {
						rec = minnum( ONE, rec * tjj );
						ZLADIV_Xv[ 0 ] = uscal_re;
						ZLADIV_Xv[ 1 ] = uscal_im;
						ZLADIV_Yv[ 0 ] = tjjs_re;
						ZLADIV_Yv[ 1 ] = tjjs_im;
						zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
						uscal_re = ZLADIV_OUTv[ 0 ];
						uscal_im = ZLADIV_OUTv[ 1 ];
					}
					if ( rec < ONE ) {
						zdscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
						xmax *= rec;
					}
				}

				computeTransposeSum( av, xv, sap, ox, sx, ip, j, N, uscal_re, uscal_im, tscal, upper, true, AP, x, strideAP, strideX, offsetAP, offsetX, csumj );

				if ( uscal_re === tscal && uscal_im === ZERO ) {
					xv[ jr ] -= csumj[ 0 ];
					xv[ ji ] -= csumj[ 1 ];
					xj = cabs1( xv, jr );

					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ ip ], -av[ ip + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ ip ], -av[ ip + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
						if ( tscal === ONE ) {
							xmax = maxnum( xmax, cabs1( xv, jr ) );
							jlen += 1;
							if ( upper ) {
								ip += jlen * sap;
							} else {
								ip -= jlen * sap;
							}
							continue;
						}
					}

					tjj = Math.abs( tjjs_re ) + Math.abs( tjjs_im );
					if ( tjj > SMLNUM ) {
						if ( tjj < ONE ) {
							if ( xj > tjj * BIGNUM ) {
								rec = ONE / xj;
								zdscal( N, rec, x, strideX, offsetX );
								scale[ 0 ] *= rec;
								xmax *= rec;
							}
						}
						ZLADIV_Xv[ 0 ] = xv[ jr ];
						ZLADIV_Xv[ 1 ] = xv[ ji ];
						ZLADIV_Yv[ 0 ] = tjjs_re;
						ZLADIV_Yv[ 1 ] = tjjs_im;
						zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
						xv[ jr ] = ZLADIV_OUTv[ 0 ];
						xv[ ji ] = ZLADIV_OUTv[ 1 ];
					} else if ( tjj > ZERO ) {
						if ( xj > tjj * BIGNUM ) {
							rec = ( tjj * BIGNUM ) / xj;
							zdscal( N, rec, x, strideX, offsetX );
							scale[ 0 ] *= rec;
							xmax *= rec;
						}
						ZLADIV_Xv[ 0 ] = xv[ jr ];
						ZLADIV_Xv[ 1 ] = xv[ ji ];
						ZLADIV_Yv[ 0 ] = tjjs_re;
						ZLADIV_Yv[ 1 ] = tjjs_im;
						zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
						xv[ jr ] = ZLADIV_OUTv[ 0 ];
						xv[ ji ] = ZLADIV_OUTv[ 1 ];
					} else {
						for ( i = 0; i < N; i++ ) {
							xv[ ox + ( i * sx ) ] = ZERO;
							xv[ ox + ( i * sx ) + 1 ] = ZERO;
						}
						xv[ jr ] = ONE;
						xv[ ji ] = ZERO;
						scale[ 0 ] = ZERO;
						xmax = ZERO;
					}
				} else {
					ZLADIV_Xv[ 0 ] = xv[ jr ];
					ZLADIV_Xv[ 1 ] = xv[ ji ];
					ZLADIV_Yv[ 0 ] = tjjs_re;
					ZLADIV_Yv[ 1 ] = tjjs_im;
					zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
					xv[ jr ] = ZLADIV_OUTv[ 0 ] - csumj[ 0 ];
					xv[ ji ] = ZLADIV_OUTv[ 1 ] - csumj[ 1 ];
				}
				xmax = maxnum( xmax, cabs1( xv, jr ) );
				jlen += 1;
				if ( upper ) {
					ip += jlen * sap;
				} else {
					ip -= jlen * sap;
				}
			}
		}
		scale[ 0 ] /= tscal;
	}

	// Restore CNORM if it was scaled
	if ( tscal !== ONE ) {
		dscal( N, ONE / tscal, CNORM, sc, offsetCNORM );
	}

	return 0;
}


// EXPORTS //

export default zlatps;
