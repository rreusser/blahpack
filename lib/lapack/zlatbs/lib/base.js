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
import ztbsv from '../../../blas/ztbsv/lib/base.js';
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


// MAIN //

/**
* Solves a complex triangular banded system with scaling to prevent overflow.
*
* Solves one of:
*   A·x = s·b   (trans = 'no-transpose')
*   Aᵀ·x = s·b (trans = 'transpose')
*   Aᴴ·x = s·b (trans = 'conjugate-transpose')
*
* where A is an N-by-N complex triangular band matrix with KD sub/super-diagonals,
* x and b are N-vectors, and s is a real scaling factor chosen to prevent overflow.
*
* @private
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {TransposeOperation} trans - 'no-transpose', 'transpose', or 'conjugate-transpose'
* @param {DiagonalType} diag - 'non-unit' or 'unit'
* @param {('no'|'yes')} normin - 'yes' if CNORM contains column norms on input, 'no' to compute them
* @param {NonNegativeInteger} N - order of the matrix
* @param {NonNegativeInteger} kd - number of sub/super-diagonals
* @param {Complex128Array} AB - triangular band matrix in band storage
* @param {integer} strideAB1 - first dimension stride of AB (complex elements)
* @param {integer} strideAB2 - second dimension stride of AB (complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for AB (complex elements)
* @param {Complex128Array} x - in/out right-hand side vector of length N
* @param {integer} strideX - stride for x (complex elements)
* @param {NonNegativeInteger} offsetX - starting index for x (complex elements)
* @param {Float64Array} scale - output: scale[0] is the scale factor s
* @param {Float64Array} CNORM - in/out column norm array of length N
* @param {integer} strideCNORM - stride for CNORM
* @param {NonNegativeInteger} offsetCNORM - starting index for CNORM
* @returns {integer} info - 0 if successful
*/
function zlatbs( uplo, trans, diag, normin, N, kd, AB, strideAB1, strideAB2, offsetAB, x, strideX, offsetX, scale, CNORM, strideCNORM, offsetCNORM ) {
	let jfirst, tscal, jlast, maind, xbnd, xmax, grow, jinc, jlen, csumj_re;
	let csumj_im, tjjs_re = NaN, tjjs_im = NaN, uscal_re, uscal_im, rec, tjj, xj;
	let jr, ji, ar, ai, xr, xi, ur, ui, j, i;

	const upper = ( uplo === 'upper' );
	const notran = ( trans === 'no-transpose' );
	const nounit = ( diag === 'non-unit' );

	const sa1 = strideAB1 * 2; // Float64 strides
	const sa2 = strideAB2 * 2;
	const oA = offsetAB * 2;
	const sc = strideCNORM;

	scale[ 0 ] = ONE;
	if ( N === 0 ) {
		return 0;
	}

	const av = reinterpret( AB, 0 );
	const xv = reinterpret( x, 0 );
	const sx = strideX * 2;
	const ox = offsetX * 2;

	// In banded storage, the main diagonal index is:

	//   upper: row kd (0-based), i.e., AB(kd+1, j) in 1-based = AB[kd, j] in 0-based

	//   lower: row 0, i.e., AB(1, j) in 1-based = AB[0, j] in 0-based

	// maind is the 0-based row index of the diagonal
	if ( upper ) {
		maind = kd;
	} else {
		maind = 0;
	}

	// Compute column norms if not provided
	if ( normin === 'no' ) {
		if ( upper ) {
			for ( j = 0; j < N; j++ ) {
				jlen = Math.min( kd, j );
				if ( jlen > 0 ) {
					// off-diagonal elements in rows (kd-jlen) to (kd-1) of column j
					CNORM[ offsetCNORM + j * sc ] = dzasum( jlen, AB, strideAB1, offsetAB + (kd - jlen) * strideAB1 + j * strideAB2 );
				} else {
					CNORM[ offsetCNORM + j * sc ] = ZERO;
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				jlen = Math.min( kd, N - j - 1 );
				if ( jlen > 0 ) {
					// off-diagonal elements in rows 1 to jlen of column j
					CNORM[ offsetCNORM + j * sc ] = dzasum( jlen, AB, strideAB1, offsetAB + 1 * strideAB1 + j * strideAB2 );
				} else {
					CNORM[ offsetCNORM + j * sc ] = ZERO;
				}
			}
		}
	}

	// Scale CNORM if necessary
	const imax = idamax( N, CNORM, sc, offsetCNORM );
	const tmax = CNORM[ offsetCNORM + imax * sc ];
	if ( tmax <= BIGNUM * HALF ) {
		tscal = ONE;
	} else {
		tscal = HALF / ( SMLNUM * tmax );
		dscal( N, tscal, CNORM, sc, offsetCNORM );
	}

	// Find max |x_j| (using CABS2 to avoid overflow)
	xmax = ZERO;
	for ( j = 0; j < N; j++ ) {
		xmax = maxnum( xmax, cabs2( xv, ox + j * sx ) );
	}
	xbnd = xmax;

	if ( notran ) {
		// Compute growth for A*x = b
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
				tjj = cabs1( av, oA + maind * sa1 + j * sa2 );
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
		// Compute growth for A^T*x = b or A^H*x = b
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
				tjj = cabs1( av, oA + maind * sa1 + j * sa2 );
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
		// Use Level 2 BLAS ztbsv
		ztbsv( uplo, trans, diag, N, kd, AB, strideAB1, strideAB2, offsetAB, x, strideX, offsetX );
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
			// Solve A * x = b (no transpose)
			for ( j = jfirst; j !== jlast; j += jinc ) {
				jr = ox + j * sx;
				ji = jr + 1;
				xj = cabs1( xv, jr );

				if ( nounit ) {
					tjjs_re = mixed.rmulRe( tscal, av[ oA + maind * sa1 + j * sa2 ], av[ oA + maind * sa1 + j * sa2 + 1 ] );
					tjjs_im = mixed.rmulIm( tscal, av[ oA + maind * sa1 + j * sa2 ], av[ oA + maind * sa1 + j * sa2 + 1 ] );
				} else {
					tjjs_re = tscal;
					tjjs_im = ZERO;
					if ( tscal === ONE ) {
						// Unit diagonal: skip to update step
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

						// Update: banded off-diagonal
						if ( upper ) {
							if ( j > 0 ) {
								jlen = Math.min( kd, j );
								SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
								SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
								zaxpy( jlen, SCALAR, AB, strideAB1, offsetAB + (kd - jlen) * strideAB1 + j * strideAB2, x, strideX, offsetX + (j - jlen) * strideX );
								i = izamax( j, x, strideX, offsetX );
								xmax = cabs1( xv, ox + i * sx );
							}
						} else if ( j < N - 1 ) {
							jlen = Math.min( kd, N - j - 1 );
							if ( jlen > 0 ) {
								SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
								SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
								zaxpy( jlen, SCALAR, AB, strideAB1, offsetAB + 1 * strideAB1 + j * strideAB2, x, strideX, offsetX + (j + 1) * strideX );
							}
							i = j + 1 + izamax( N - j - 1, x, strideX, offsetX + (j + 1) * strideX );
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
					// Singular: set x(1:n)=0, x(j)=1, scale=0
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

				// Scale x if necessary to avoid overflow when adding column j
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

				// Update off-diagonal (banded)
				if ( upper ) {
					if ( j > 0 ) {
						jlen = Math.min( kd, j );
						SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
						SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
						zaxpy( jlen, SCALAR, AB, strideAB1, offsetAB + (kd - jlen) * strideAB1 + j * strideAB2, x, strideX, offsetX + (j - jlen) * strideX );
						i = izamax( j, x, strideX, offsetX );
						xmax = cabs1( xv, ox + i * sx );
					}
				} else if ( j < N - 1 ) {
					jlen = Math.min( kd, N - j - 1 );
					if ( jlen > 0 ) {
						SCALAR.re = -mixed.rmulRe( tscal, xv[ jr ], xv[ ji ] );
						SCALAR.im = -mixed.rmulIm( tscal, xv[ jr ], xv[ ji ] );
						zaxpy( jlen, SCALAR, AB, strideAB1, offsetAB + 1 * strideAB1 + j * strideAB2, x, strideX, offsetX + (j + 1) * strideX );
					}
					i = j + 1 + izamax( N - j - 1, x, strideX, offsetX + (j + 1) * strideX );
					xmax = cabs1( xv, ox + i * sx );
				}
			}
		} else if ( trans === 'transpose' ) {
			// Solve A^T * x = b (transpose, non-conjugate)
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
						tjjs_re = mixed.rmulRe( tscal, av[ oA + maind * sa1 + j * sa2 ], av[ oA + maind * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + maind * sa1 + j * sa2 ], av[ oA + maind * sa1 + j * sa2 + 1 ] );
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

				// Compute dot product
				csumj_re = ZERO;
				csumj_im = ZERO;

				if ( uscal_re === ONE && uscal_im === ZERO ) {
					// Use BLAS zdotu
					if ( upper ) {
						jlen = Math.min( kd, j );
						if ( jlen > 0 ) {
							zdotuAssign( jlen, AB, strideAB1, offsetAB + (kd - jlen) * strideAB1 + j * strideAB2, x, strideX, offsetX + (j - jlen) * strideX, DOT, 0 );
							csumj_re = DOT[ 0 ];
							csumj_im = DOT[ 1 ];
						}
					} else {
						jlen = Math.min( kd, N - j - 1 );
						if ( jlen > 1 ) {
							zdotuAssign( jlen, AB, strideAB1, offsetAB + 1 * strideAB1 + j * strideAB2, x, strideX, offsetX + (j + 1) * strideX, DOT, 0 );
							csumj_re = DOT[ 0 ];
							csumj_im = DOT[ 1 ];
						}
					}
				} else {
					// Inline scaled dot product
					if ( upper ) {
						jlen = Math.min( kd, j );
						for ( i = 0; i < jlen; i++ ) {
							ar = av[ oA + (kd - jlen + i) * sa1 + j * sa2 ];
							ai = av[ oA + (kd - jlen + i) * sa1 + j * sa2 + 1 ];

							// (AB_ij * uscal) * x(j-jlen+i)
							ur = ar * uscal_re - ai * uscal_im;
							ui = ar * uscal_im + ai * uscal_re;
							xr = xv[ ox + (j - jlen + i) * sx ];
							xi = xv[ ox + (j - jlen + i) * sx + 1 ];
							csumj_re += ur * xr - ui * xi;
							csumj_im += ur * xi + ui * xr;
						}
					} else {
						jlen = Math.min( kd, N - j - 1 );
						for ( i = 0; i < jlen; i++ ) {
							ar = av[ oA + (i + 1) * sa1 + j * sa2 ];
							ai = av[ oA + (i + 1) * sa1 + j * sa2 + 1 ];
							ur = ar * uscal_re - ai * uscal_im;
							ui = ar * uscal_im + ai * uscal_re;
							xr = xv[ ox + (j + 1 + i) * sx ];
							xi = xv[ ox + (j + 1 + i) * sx + 1 ];
							csumj_re += ur * xr - ui * xi;
							csumj_im += ur * xi + ui * xr;
						}
					}
				}

				if ( uscal_re === tscal && uscal_im === ZERO ) {
					// x(j) = (x(j) - CSUMJ) / A(j,j)
					xv[ jr ] -= csumj_re;
					xv[ ji ] -= csumj_im;
					xj = cabs1( xv, jr );

					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ oA + maind * sa1 + j * sa2 ], av[ oA + maind * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + maind * sa1 + j * sa2 ], av[ oA + maind * sa1 + j * sa2 + 1 ] );
					} else {
						tjjs_re = tscal;
						tjjs_im = ZERO;
						if ( tscal === ONE ) {
							// Skip division for unit diagonal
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
					// x(j) = x(j)/A(j,j) - CSUMJ
					ZLADIV_Xv[ 0 ] = xv[ jr ];
					ZLADIV_Xv[ 1 ] = xv[ ji ];
					ZLADIV_Yv[ 0 ] = tjjs_re;
					ZLADIV_Yv[ 1 ] = tjjs_im;
					zladiv( ZLADIV_X, 0, ZLADIV_Y, 0, ZLADIV_OUT, 0 );
					xv[ jr ] = ZLADIV_OUTv[ 0 ] - csumj_re;
					xv[ ji ] = ZLADIV_OUTv[ 1 ] - csumj_im;
				}
				xmax = maxnum( xmax, cabs1( xv, jr ) );
			}
		} else {
			// Solve A^H * x = b (conjugate transpose)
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
						// conj(AB(maind, j)) * tscal
						tjjs_re = mixed.rmulRe( tscal, av[ oA + maind * sa1 + j * sa2 ], -av[ oA + maind * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + maind * sa1 + j * sa2 ], -av[ oA + maind * sa1 + j * sa2 + 1 ] );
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

				// Compute conjugate dot product
				csumj_re = ZERO;
				csumj_im = ZERO;

				if ( uscal_re === ONE && uscal_im === ZERO ) {
					// Use BLAS zdotc
					if ( upper ) {
						jlen = Math.min( kd, j );
						if ( jlen > 0 ) {
							zdotcAssign( jlen, AB, strideAB1, offsetAB + (kd - jlen) * strideAB1 + j * strideAB2, x, strideX, offsetX + (j - jlen) * strideX, DOT, 0 );
							csumj_re = DOT[ 0 ];
							csumj_im = DOT[ 1 ];
						}
					} else {
						jlen = Math.min( kd, N - j - 1 );
						if ( jlen > 1 ) {
							zdotcAssign( jlen, AB, strideAB1, offsetAB + 1 * strideAB1 + j * strideAB2, x, strideX, offsetX + (j + 1) * strideX, DOT, 0 );
							csumj_re = DOT[ 0 ];
							csumj_im = DOT[ 1 ];
						}
					}
				} else {
					// Inline scaled conjugate dot product
					if ( upper ) {
						jlen = Math.min( kd, j );
						for ( i = 0; i < jlen; i++ ) {
							ar = av[ oA + (kd - jlen + i) * sa1 + j * sa2 ];
							ai = -av[ oA + (kd - jlen + i) * sa1 + j * sa2 + 1 ]; // conjugate
							ur = ar * uscal_re - ai * uscal_im;
							ui = ar * uscal_im + ai * uscal_re;
							xr = xv[ ox + (j - jlen + i) * sx ];
							xi = xv[ ox + (j - jlen + i) * sx + 1 ];
							csumj_re += ur * xr - ui * xi;
							csumj_im += ur * xi + ui * xr;
						}
					} else {
						jlen = Math.min( kd, N - j - 1 );
						for ( i = 0; i < jlen; i++ ) {
							ar = av[ oA + (i + 1) * sa1 + j * sa2 ];
							ai = -av[ oA + (i + 1) * sa1 + j * sa2 + 1 ]; // conjugate
							ur = ar * uscal_re - ai * uscal_im;
							ui = ar * uscal_im + ai * uscal_re;
							xr = xv[ ox + (j + 1 + i) * sx ];
							xi = xv[ ox + (j + 1 + i) * sx + 1 ];
							csumj_re += ur * xr - ui * xi;
							csumj_im += ur * xi + ui * xr;
						}
					}
				}

				if ( uscal_re === tscal && uscal_im === ZERO ) {
					xv[ jr ] -= csumj_re;
					xv[ ji ] -= csumj_im;
					xj = cabs1( xv, jr );

					if ( nounit ) {
						tjjs_re = mixed.rmulRe( tscal, av[ oA + maind * sa1 + j * sa2 ], -av[ oA + maind * sa1 + j * sa2 + 1 ] );
						tjjs_im = mixed.rmulIm( tscal, av[ oA + maind * sa1 + j * sa2 ], -av[ oA + maind * sa1 + j * sa2 + 1 ] ); // conjugate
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
					xv[ jr ] = ZLADIV_OUTv[ 0 ] - csumj_re;
					xv[ ji ] = ZLADIV_OUTv[ 1 ] - csumj_im;
				}
				xmax = maxnum( xmax, cabs1( xv, jr ) );
			}
		}
		scale[ 0 ] /= tscal;
	}

	// Scale the column norms by 1/TSCAL for return
	if ( tscal !== ONE ) {
		dscal( N, ONE / tscal, CNORM, sc, offsetCNORM );
	}

	return 0;
}


// EXPORTS //

export default zlatbs;
