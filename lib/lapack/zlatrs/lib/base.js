/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, no-mixed-operators, max-lines-per-function */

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
import ztrsv from '../../../blas/ztrsv/lib/base.js';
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

// Machine constants
const SMLNUM = dlamch( 'safe-minimum' ) / dlamch( 'precision' );
const BIGNUM = ONE / SMLNUM;
const RMAX = dlamch( 'overflow' );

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
* Helper to compute the off-diagonal sum for transpose/conjugate-transpose cases.
*
* @private
* @param {Float64Array} av - Float64 view of `A`
* @param {Float64Array} xv - Float64 view of `x`
* @param {number} oA - starting index for `A` (in Float64 elements)
* @param {number} ox - starting index for `x` (in Float64 elements)
* @param {number} sa1 - first dimension stride of `A` (in Float64 elements)
* @param {number} sa2 - second dimension stride of `A` (in Float64 elements)
* @param {number} sx - stride for `x` (in Float64 elements)
* @param {number} j - column index of `A` (0-based)
* @param {number} N - order of the matrix
* @param {number} uscalRe - real part of the scale factor applied to each term
* @param {number} uscalIm - imaginary part of the scale factor applied to each term
* @param {number} tscal - scale factor applied to `A` (unused here)
* @param {boolean} upper - true if `A` is upper triangular
* @param {boolean} conjugate - true to conjugate `A` (conjugate-transpose case)
* @param {Complex128Array} A - N-by-N triangular matrix
* @param {Complex128Array} x - in/out right-hand side vector of length N
* @param {number} strideA1 - first dimension stride of A (complex elements)
* @param {number} strideA2 - second dimension stride of A (complex elements)
* @param {number} offsetA - starting index for A (complex elements)
* @param {number} strideX - stride for x (complex elements)
* @param {number} offsetX - starting index for x (complex elements)
* @param {number[]} out - two-element output array receiving the real and imaginary parts of the sum
*/
function computeTransposeSum( av, xv, oA, ox, sa1, sa2, sx, j, N, uscalRe, uscalIm, tscal, upper, conjugate, A, x, strideA1, strideA2, offsetA, strideX, offsetX, out ) {
	let csumjR = ZERO;
	let csumjI = ZERO;
	let ar, ai, xr, xi, ur, ui, i;

	if ( uscalRe === ONE && uscalIm === ZERO ) {
		// Use BLAS dot product
		if ( conjugate ) {
			if ( upper ) {
				if ( j > 0 ) {
					zdotcAssign( j, A, strideA1, offsetA + j * strideA2, x, strideX, offsetX, DOT, 0 );
					csumjR = DOT[ 0 ];
					csumjI = DOT[ 1 ];
				}
			} else if ( j < N - 1 ) {
				zdotcAssign( N - j - 1, A, strideA1, offsetA + ( j + 1 ) * strideA1 + j * strideA2, x, strideX, offsetX + ( j + 1 ) * strideX, DOT, 0 );
				csumjR = DOT[ 0 ];
				csumjI = DOT[ 1 ];
			}
		} else if ( upper ) {
			if ( j > 0 ) {
				zdotuAssign( j, A, strideA1, offsetA + j * strideA2, x, strideX, offsetX, DOT, 0 );
				csumjR = DOT[ 0 ];
				csumjI = DOT[ 1 ];
			}
		} else if ( j < N - 1 ) {
			zdotuAssign( N - j - 1, A, strideA1, offsetA + ( j + 1 ) * strideA1 + j * strideA2, x, strideX, offsetX + ( j + 1 ) * strideX, DOT, 0 );
			csumjR = DOT[ 0 ];
			csumjI = DOT[ 1 ];
		}
	} else {
		// Scale each term individually
		if ( upper ) {
			for ( i = 0; i < j; i++ ) {
				ar = av[ oA + i * sa1 + j * sa2 ];
				ai = ( conjugate ) ? -av[ oA + i * sa1 + j * sa2 + 1 ] : av[ oA + i * sa1 + j * sa2 + 1 ];

				// (A_ij * uscal) * x(i)
				ur = ar * uscalRe - ai * uscalIm;
				ui = ar * uscalIm + ai * uscalRe;
				xr = xv[ ox + i * sx ];
				xi = xv[ ox + i * sx + 1 ];
				csumjR += ur * xr - ui * xi;
				csumjI += ur * xi + ui * xr;
			}
		} else if ( j < N - 1 ) {
			for ( i = j + 1; i < N; i++ ) {
				ar = av[ oA + i * sa1 + j * sa2 ];
				ai = ( conjugate ) ? -av[ oA + i * sa1 + j * sa2 + 1 ] : av[ oA + i * sa1 + j * sa2 + 1 ];
				ur = ar * uscalRe - ai * uscalIm;
				ui = ar * uscalIm + ai * uscalRe;
				xr = xv[ ox + i * sx ];
				xi = xv[ ox + i * sx + 1 ];
				csumjR += ur * xr - ui * xi;
				csumjI += ur * xi + ui * xr;
			}
		}
	}

	out[ 0 ] = csumjR;
	out[ 1 ] = csumjI;
	return out;
}


// MAIN //

/**
* Solves a complex triangular system with scaling to prevent overflow.
*
* Solves one of:
*   A·x = s·b   (trans = 'N')
*   Aᵀ·x = s·b (trans = 'T')
*   Aᴴ·x = s·b (trans = 'C')
*
* where A is an N-by-N complex triangular matrix, x and b are N-vectors,
* and s is a real scaling factor chosen to prevent overflow.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {('no'|'yes')} normin - `'yes'` if CNORM contains column norms on input, `'no'` to compute them
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - N-by-N triangular matrix
* @param {integer} strideA1 - first dimension stride of A (complex elements)
* @param {integer} strideA2 - second dimension stride of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} x - in/out right-hand side vector of length N
* @param {integer} strideX - stride for x (complex elements)
* @param {NonNegativeInteger} offsetX - starting index for x (complex elements)
* @param {Float64Array} scale - output: scale[0] is the scale factor s
* @param {Float64Array} CNORM - in/out column norm array of length N
* @param {integer} strideCNORM - stride for CNORM
* @param {NonNegativeInteger} offsetCNORM - starting index for CNORM
* @returns {integer} info - 0 if successful
*/
function zlatrs( uplo, trans, diag, normin, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX, scale, CNORM, strideCNORM, offsetCNORM ) {
	let jfirst, tscal, jlast, xbnd, xmax, grow, tmax, jinc, tjjs_re = NaN, tjjs_im = NaN;
	let uscal_re, uscal_im, rec, tjj, xj, jr, ji, j, i;

	const sa1 = strideA1 * 2; // Float64 strides
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	const sc = strideCNORM;

	const upper = ( uplo === 'upper' );
	const notran = ( trans === 'no-transpose' );
	const nounit = ( diag === 'non-unit' );

	scale[ 0 ] = ONE;
	if ( N === 0 ) {
		return 0;
	}

	const av = reinterpret( A, 0 );
	const xv = reinterpret( x, 0 );
	const sx = strideX * 2;
	const ox = offsetX * 2;
	const csumj = [ ZERO, ZERO ];

	// Compute column norms if not provided
	if ( normin === 'no' ) {
		if ( upper ) {
			for ( j = 0; j < N; j++ ) {
				CNORM[ offsetCNORM + j * sc ] = dzasum( j, A, strideA1, offsetA + j * strideA2 );
			}
		} else {
			for ( j = 0; j < N - 1; j++ ) {
				CNORM[ offsetCNORM + j * sc ] = dzasum( N - j - 1, A, strideA1, offsetA + ( j + 1 ) * strideA1 + j * strideA2 );
			}
			CNORM[ offsetCNORM + ( N - 1 ) * sc ] = ZERO;
		}
	}

	// Scale CNORM if overflow would occur
	const imax = idamax( N, CNORM, sc, offsetCNORM );
	tmax = CNORM[ offsetCNORM + imax * sc ];
	if ( tmax <= BIGNUM * HALF ) {
		tscal = ONE;
	} else if ( tmax <= RMAX ) {
		tscal = HALF / ( SMLNUM * tmax );
		dscal( N, tscal, CNORM, sc, offsetCNORM );
	} else {
		// Overflow even in CNORM — try element-wise recompute
		tmax = ZERO;
		if ( upper ) {
			for ( j = 1; j < N; j++ ) {
				for ( i = 0; i < j; i++ ) {
					tmax = maxnum( maxnum( tmax, Math.abs( av[ oA + i * sa1 + j * sa2 ] ) ), Math.abs( av[ oA + i * sa1 + j * sa2 + 1 ] ) );
				}
			}
		} else {
			for ( j = 0; j < N - 1; j++ ) {
				for ( i = j + 1; i < N; i++ ) {
					tmax = maxnum( maxnum( tmax, Math.abs( av[ oA + i * sa1 + j * sa2 ] ) ), Math.abs( av[ oA + i * sa1 + j * sa2 + 1 ] ) );
				}
			}
		}

		if ( tmax <= RMAX ) {
			tscal = ONE / ( SMLNUM * tmax );
			for ( j = 0; j < N; j++ ) {
				if ( CNORM[ offsetCNORM + j * sc ] <= RMAX ) {
					CNORM[ offsetCNORM + j * sc ] *= tscal;
				} else {
					// Recompute from scratch
					const newTscal = TWO * tscal; // eslint-disable-line no-var
					CNORM[ offsetCNORM + j * sc ] = ZERO;
					if ( upper ) {
						for ( i = 0; i < j; i++ ) {
							CNORM[ offsetCNORM + j * sc ] += newTscal * cabs2( av, oA + i * sa1 + j * sa2 );
						}
					} else {
						for ( i = j + 1; i < N; i++ ) {
							CNORM[ offsetCNORM + j * sc ] += newTscal * cabs2( av, oA + i * sa1 + j * sa2 );
						}
					}
				}
			}
		} else {
			// tmax too large, just do plain ztrsv
			ztrsv( uplo, trans, diag, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX );
			return 0;
		}
	}

	// Find max |x_j|
	xmax = ZERO;
	for ( j = 0; j < N; j++ ) {
		xmax = maxnum( xmax, cabs2( xv, ox + j * sx ) );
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
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				tjj = cabs1( av, oA + j * sa1 + j * sa2 );
				if ( tjj >= SMLNUM ) {
					xbnd = minnum( xbnd, minnum( ONE, tjj ) * grow );
				} else {
					// M(j) could overflow, set XBND to 0.
					xbnd = ZERO;
				}
				if ( tjj + CNORM[ offsetCNORM + j * sc ] >= SMLNUM ) {
					grow *= ( tjj / ( tjj + CNORM[ offsetCNORM + j * sc ] ) );
				} else {
					grow = ZERO;
				}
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
				grow *= ( ONE / ( ONE + CNORM[ offsetCNORM + j * sc ] ) );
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
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				xj = ONE + CNORM[ offsetCNORM + j * sc ];
				grow = minnum( grow, xbnd / xj );
				tjj = cabs1( av, oA + j * sa1 + j * sa2 );
				if ( tjj >= SMLNUM ) {
					if ( xj > tjj ) {
						xbnd *= ( tjj / xj );
					}
				} else {
					// M(j) could overflow, set XBND to 0.
					xbnd = ZERO;
				}
			}
			grow = minnum( grow, xbnd );
		} else {
			grow = minnum( ONE, HALF / maxnum( xbnd, SMLNUM ) );
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				xj = ONE + CNORM[ offsetCNORM + j * sc ];
				grow /= xj;
			}
		}
	}

	if ( ( grow * tscal ) > SMLNUM ) {
		// Use fast path: ztrsv
		ztrsv( uplo, trans, diag, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX );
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
			// Solve A*x = b (no transpose)
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + j * sx;
				ji = jr + 1;
				xj = cabs1( xv, jr );

				if ( nounit ) {
					// Tjjs = A(j,j) * tscal
					tjjs_re = mixed.rmulRe( tscal, av[ oA + j * sa1 + j * sa2 ], av[ oA + j * sa1 + j * sa2 + 1 ] );
					tjjs_im = mixed.rmulIm( tscal, av[ oA + j * sa1 + j * sa2 ], av[ oA + j * sa1 + j * sa2 + 1 ] );
				} else {
					tjjs_re = tscal;
					tjjs_im = ZERO;
					if ( tscal === ONE ) {
						// Unit diagonal: skip division (Fortran label 110)
						xj = cabs1( xv, jr );
						if ( xj > ONE ) {
							rec = ONE / xj;
							if ( CNORM[ offsetCNORM + j * sc ] > ( BIGNUM - xmax ) * rec ) {
								rec *= HALF;
								zdscal( N, rec, x, strideX, offsetX );
								scale[ 0 ] *= rec;
							}
						} else if ( xj * CNORM[ offsetCNORM + j * sc ] > ( BIGNUM - xmax ) ) {
							zdscal( N, HALF, x, strideX, offsetX );
							scale[ 0 ] *= HALF;
						}

						if ( upper ) {
							if ( j > 0 ) {
								SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
								SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
								zaxpy( j, SCALAR, A, strideA1, offsetA + j * strideA2, x, strideX, offsetX );
								i = izamax( j, x, strideX, offsetX );
								xmax = cabs1( xv, ox + i * sx );
							}
						} else if ( j < N - 1 ) {
							SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
							SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
							zaxpy( N - j - 1, SCALAR, A, strideA1, offsetA + ( j + 1 ) * strideA1 + j * strideA2, x, strideX, offsetX + ( j + 1 ) * strideX );
							i = j + 1 + izamax( N - j - 1, x, strideX, offsetX + ( j + 1 ) * strideX );
							xmax = cabs1( xv, ox + i * sx );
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
					// x(j) = x(j) / tjjs (complex division)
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
						if ( CNORM[ offsetCNORM + j * sc ] > ONE ) {
							rec /= CNORM[ offsetCNORM + j * sc ];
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
						xv[ ox + i * sx ] = ZERO;
						xv[ ox + i * sx + 1 ] = ZERO;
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
					if ( CNORM[ offsetCNORM + j * sc ] > ( BIGNUM - xmax ) * rec ) {
						rec *= HALF;
						zdscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
					}
				} else if ( xj * CNORM[ offsetCNORM + j * sc ] > ( BIGNUM - xmax ) ) {
					zdscal( N, HALF, x, strideX, offsetX );
					scale[ 0 ] *= HALF;
				}

				if ( upper ) {
					if ( j > 0 ) {
						SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
						SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
						zaxpy( j, SCALAR, A, strideA1, offsetA + j * strideA2, x, strideX, offsetX );
						i = izamax( j, x, strideX, offsetX );
						xmax = cabs1( xv, ox + i * sx );
					}
				} else if ( j < N - 1 ) {
					SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
					SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
					zaxpy( N - j - 1, SCALAR, A, strideA1, offsetA + ( j + 1 ) * strideA1 + j * strideA2, x, strideX, offsetX + ( j + 1 ) * strideX );
					i = j + 1 + izamax( N - j - 1, x, strideX, offsetX + ( j + 1 ) * strideX );
					xmax = cabs1( xv, ox + i * sx );
				}
			}
		} else if ( trans === 'transpose' ) {
			// Solve A^T*x = b (transpose, non-conjugate)
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + j * sx;
				ji = jr + 1;
				xj = cabs1( xv, jr );
				uscal_re = tscal;
				uscal_im = ZERO;
				rec = ONE / maxnum( xmax, ONE );

				if ( CNORM[ offsetCNORM + j * sc ] > ( BIGNUM - xj ) * rec ) {
					rec *= HALF;
					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ oA + j * sa1 + j * sa2 ], av[ oA + j * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + j * sa1 + j * sa2 ], av[ oA + j * sa1 + j * sa2 + 1 ] );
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

				computeTransposeSum( av, xv, oA, ox, sa1, sa2, sx, j, N, uscal_re, uscal_im, tscal, upper, false, A, x, strideA1, strideA2, offsetA, strideX, offsetX, csumj );

				if ( uscal_re === tscal && uscal_im === ZERO ) {
					xv[ jr ] -= csumj[ 0 ];
					xv[ ji ] -= csumj[ 1 ];
					xj = cabs1( xv, jr );

					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ oA + j * sa1 + j * sa2 ], av[ oA + j * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + j * sa1 + j * sa2 ], av[ oA + j * sa1 + j * sa2 + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
						if ( tscal === ONE ) {
							xmax = maxnum( xmax, cabs1( xv, jr ) );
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
							xv[ ox + i * sx ] = ZERO;
							xv[ ox + i * sx + 1 ] = ZERO;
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
			}
		} else {
			// Solve A^H*x = b (conjugate transpose)
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + j * sx;
				ji = jr + 1;
				xj = cabs1( xv, jr );
				uscal_re = tscal;
				uscal_im = ZERO;
				rec = ONE / maxnum( xmax, ONE );

				if ( CNORM[ offsetCNORM + j * sc ] > ( BIGNUM - xj ) * rec ) {
					rec *= HALF;
					if ( nounit ) {
						// Tjjs = conj(A(j,j)) * tscal
						tjjs_re = mixed.rmulRe( tscal, av[ oA + j * sa1 + j * sa2 ], -av[ oA + j * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + j * sa1 + j * sa2 ], -av[ oA + j * sa1 + j * sa2 + 1 ] );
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

				computeTransposeSum( av, xv, oA, ox, sa1, sa2, sx, j, N, uscal_re, uscal_im, tscal, upper, true, A, x, strideA1, strideA2, offsetA, strideX, offsetX, csumj );

				if ( uscal_re === tscal && uscal_im === ZERO ) {
					xv[ jr ] -= csumj[ 0 ];
					xv[ ji ] -= csumj[ 1 ];
					xj = cabs1( xv, jr );

					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ oA + j * sa1 + j * sa2 ], -av[ oA + j * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + j * sa1 + j * sa2 ], -av[ oA + j * sa1 + j * sa2 + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
						if ( tscal === ONE ) {
							xmax = maxnum( xmax, cabs1( xv, jr ) );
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
							xv[ ox + i * sx ] = ZERO;
							xv[ ox + i * sx + 1 ] = ZERO;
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

export default zlatrs;
