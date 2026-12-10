/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dasum from '../../../blas/dasum/lib/base.js';
import daxpy from '../../../blas/daxpy/lib/base.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dtrsv from '../../../blas/dtrsv/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import dlange from '../../dlange/lib/base.js';


// VARIABLES //

// DLAMCH('S') / DLAMCH('E') => safe minimum / precision
const SMLNUM = 2.2250738585072014e-308 / 2.220446049250313e-16; // DLAMCH( 'Safe minimum' ) / DLAMCH( 'Precision' )
const BIGNUM = 1.0 / SMLNUM;
const HALF = 0.5;
const RMAX = 1.7976931348623157e+308; // DLAMCH('O')

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const WORK = new Float64Array( 1 );


// MAIN //

/**
* Solves a triangular system with scaling to prevent overflow.
*
* `A*x = s*b  (trans = 'no-transpose')`
* `A^T*x = s*b`  (trans = 'transpose' or 'C')
*
* where A is an N-by-N triangular matrix, x and b are N-vectors, and s is a
* scaling factor chosen to prevent overflow. The scale factor s is returned
* in `scale[0]`.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} trans - `'no-transpose'` or `'transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {('no'|'yes')} normin - `'yes'` if CNORM contains column norms on input, `'no'` to compute them
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} A - N-by-N triangular matrix
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} x - in/out right-hand side vector of length N
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {Float64Array} scale - out: scale[0] is the scale factor s
* @param {Float64Array} CNORM - in/out column norm array of length N
* @param {integer} strideCNORM - stride length for `CNORM`
* @param {NonNegativeInteger} offsetCNORM - starting index for `CNORM`
* @returns {integer} info - 0 if successful
*/
function dlatrs( uplo, trans, diag, normin, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX, scale, CNORM, strideCNORM, offsetCNORM ) {
	let jfirst, tscal, uscal, jlast, xbnd, xmax, grow, sumj, tjjs = NaN, tmax, jinc;
	let work, rec, tjj, xj, ci, j, i;

	const sa1 = strideA1;
	const sa2 = strideA2;
	const sc = strideCNORM;

	const upper = ( uplo === 'upper' );
	const notran = ( trans === 'no-transpose' );
	const nounit = ( diag === 'non-unit' );

	scale[ 0 ] = 1.0;
	if ( N === 0 ) {
		return 0;
	}

	// Compute column norms if not provided
	if ( normin === 'no' ) {
		if ( upper ) {
			for ( j = 0; j < N; j++ ) {
				CNORM[ offsetCNORM + (j * sc) ] = dasum( j, A, sa1, offsetA + (j * sa2) );
			}
		} else {
			for ( j = 0; j < N - 1; j++ ) {
				CNORM[ offsetCNORM + (j * sc) ] = dasum( N - j - 1, A, sa1, offsetA + (( j + 1 ) * sa1) + (j * sa2) );
			}
			CNORM[ offsetCNORM + (( N - 1 ) * sc) ] = 0.0;
		}
	}

	// Scale CNORM if overflow would occur during growth estimation
	const imax = idamax( N, CNORM, sc, offsetCNORM );
	tmax = CNORM[ offsetCNORM + (imax * sc) ];
	if ( tmax <= BIGNUM ) {
		tscal = 1.0;
	} else if ( tmax <= RMAX ) {
		tscal = 1.0 / ( SMLNUM * tmax );
		dscal( N, tscal, CNORM, sc, offsetCNORM );
	} else {
		// Overflow even after scaling — recompute using dlange
		tmax = 0.0;
		work = WORK;
		work[ 0 ] = 0.0;
		if ( upper ) {
			for ( j = 1; j < N; j++ ) {
				tmax = maxnum(dlange( 'max', j, 1, A, sa1, sa2, offsetA + (j * sa2), work, 1, 0 ), tmax);
			}
		} else {
			for ( j = 0; j < N - 1; j++ ) {
				tmax = maxnum(dlange( 'max', N - j - 1, 1, A, sa1, sa2, offsetA + (( j + 1 ) * sa1) + (j * sa2), work, 1, 0 ), tmax);
			}
		}
		if ( tmax <= RMAX ) {
			tscal = 1.0 / ( SMLNUM * tmax );
			for ( j = 0; j < N; j++ ) {
				ci = offsetCNORM + (j * sc);
				if ( CNORM[ ci ] <= RMAX ) {
					CNORM[ ci ] *= tscal;
				} else {
					// Recompute from scratch
					CNORM[ ci ] = 0.0;
					if ( upper ) {
						for ( i = 0; i < j; i++ ) {
							CNORM[ ci ] += tscal * Math.abs( A[ offsetA + (i * sa1) + (j * sa2) ] );
						}
					} else {
						for ( i = j + 1; i < N; i++ ) {
							CNORM[ ci ] += tscal * Math.abs( A[ offsetA + (i * sa1) + (j * sa2) ] );
						}
					}
				}
			}
		} else {
			// tmax is so large we just do a plain dtrsv
			dtrsv( uplo, trans, diag, N, A, sa1, sa2, offsetA, x, strideX, offsetX );
			return 0;
		}
	}

	// Determine iteration order and compute initial growth bound
	j = idamax( N, x, strideX, offsetX );
	xmax = Math.abs( x[ offsetX + (j * strideX) ] );
	xbnd = xmax;

	if ( notran ) {
		if ( upper ) {
			jfirst = N - 1;
			jlast = -1;
			jinc = -1;
		} else {
			jfirst = 0;
			jlast = N;
			jinc = 1;
		}

		if ( tscal !== 1.0 ) {
			grow = 0.0;
		} else if ( nounit ) {
			// Non-transpose, non-unit diagonal
			grow = 1.0 / maxnum( xbnd, SMLNUM );
			xbnd = grow;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				tjj = Math.abs( A[ offsetA + (j * sa1) + (j * sa2) ] );
				xbnd = minnum( xbnd, minnum( 1.0, tjj ) * grow );
				if ( tjj + CNORM[ offsetCNORM + (j * sc) ] >= SMLNUM ) {
					grow *= ( tjj / ( tjj + CNORM[ offsetCNORM + (j * sc) ] ) );
				} else {
					grow = 0.0;
				}
			}
			// Fortran leaves this loop early with `GO TO 50`, which jumps past
			// `GROW = XBND`; apply it only when the loop ran to completion.
			if ( j === jlast ) {
				grow = xbnd;
			}
		} else {
			// Non-transpose, unit diagonal
			grow = minnum( 1.0, 1.0 / maxnum( xbnd, SMLNUM ) );
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				grow *= ( 1.0 / ( 1.0 + CNORM[ offsetCNORM + (j * sc) ] ) );
			}
		}
	} else {
		// Transpose
		if ( upper ) {
			jfirst = 0;
			jlast = N;
			jinc = 1;
		} else {
			jfirst = N - 1;
			jlast = -1;
			jinc = -1;
		}

		if ( tscal !== 1.0 ) {
			grow = 0.0;
		} else if ( nounit ) {
			grow = 1.0 / maxnum( xbnd, SMLNUM );
			xbnd = grow;
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				xj = 1.0 + CNORM[ offsetCNORM + (j * sc) ];
				grow = minnum( grow, xbnd / xj );
				tjj = Math.abs( A[ offsetA + (j * sa1) + (j * sa2) ] );
				if ( xj > tjj ) {
					xbnd *= ( tjj / xj );
				}
			}
			grow = minnum( grow, xbnd );
		} else {
			grow = minnum( 1.0, 1.0 / maxnum( xbnd, SMLNUM ) );
			for ( j = jfirst; j !== jlast; j += jinc ) {
				if ( grow <= SMLNUM ) {
					break;
				}
				xj = 1.0 + CNORM[ offsetCNORM + (j * sc) ];
				grow /= xj;
			}
		}
	}

	if ( ( grow * tscal ) > SMLNUM ) {
		// Use the fast path (dtrsv)
		dtrsv( uplo, trans, diag, N, A, sa1, sa2, offsetA, x, strideX, offsetX );
	} else {
		// Use the careful solve path
		if ( xmax > BIGNUM ) {
			scale[ 0 ] = BIGNUM / xmax;
			dscal( N, scale[ 0 ], x, strideX, offsetX );
			xmax = BIGNUM;
		}

		if ( notran ) {
			// Solve A * x = b (non-transpose)
			for ( j = jfirst; j !== jlast; j += jinc ) {
				xj = Math.abs( x[ offsetX + (j * strideX) ] );
				if ( nounit ) {
					tjjs = A[ offsetA + (j * sa1) + (j * sa2) ] * tscal;
				} else {
					tjjs = tscal;
					if ( tscal === 1.0 ) {
						// Skip diagonal division for unit diagonal
						// (Go to label 100 in Fortran)
						// Update xj after "division"
						xj = Math.abs( x[ offsetX + (j * strideX) ] );

						// Fall through to the off-diagonal update
						if ( xj > 1.0 ) {
							rec = 1.0 / xj;
							if ( CNORM[ offsetCNORM + (j * sc) ] > ( BIGNUM - xmax ) * rec ) {
								rec *= HALF;
								dscal( N, rec, x, strideX, offsetX );
								scale[ 0 ] *= rec;
							}
						} else if ( xj * CNORM[ offsetCNORM + (j * sc) ] > ( BIGNUM - xmax ) ) {
							dscal( N, HALF, x, strideX, offsetX );
							scale[ 0 ] *= HALF;
						}

						if ( upper ) {
							if ( j > 0 ) {
								daxpy( j, -(x[ offsetX + (j * strideX) ] * tscal), A, sa1, offsetA + (j * sa2), x, strideX, offsetX );
								i = idamax( j, x, strideX, offsetX );
								xmax = Math.abs( x[ offsetX + (i * strideX) ] );
							}
						} else if ( j < N - 1 ) {
							daxpy( N - j - 1, -(x[ offsetX + (j * strideX) ] * tscal), A, sa1, offsetA + (( j + 1 ) * sa1) + (j * sa2), x, strideX, offsetX + (( j + 1 ) * strideX) );
							i = j + 1 + idamax( N - j - 1, x, strideX, offsetX + (( j + 1 ) * strideX) );
							xmax = Math.abs( x[ offsetX + (i * strideX) ] );
						}
						continue;
					}
				}
				tjj = Math.abs( tjjs );
				if ( tjj > SMLNUM ) {
					if ( tjj < 1.0 ) {
						if ( xj > tjj * BIGNUM ) {
							rec = 1.0 / xj;
							dscal( N, rec, x, strideX, offsetX );
							scale[ 0 ] *= rec;
							xmax *= rec;
						}
					}
					x[ offsetX + (j * strideX) ] /= tjjs;
					xj = Math.abs( x[ offsetX + (j * strideX) ] );
				} else if ( tjj > 0.0 ) {
					if ( xj > tjj * BIGNUM ) {
						rec = ( tjj * BIGNUM ) / xj;
						if ( CNORM[ offsetCNORM + (j * sc) ] > 1.0 ) {
							rec /= CNORM[ offsetCNORM + (j * sc) ];
						}
						dscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
						xmax *= rec;
					}
					x[ offsetX + (j * strideX) ] /= tjjs;
					xj = Math.abs( x[ offsetX + (j * strideX) ] );
				} else {
					// tjj === 0: singular matrix
					for ( i = 0; i < N; i++ ) {
						x[ offsetX + (i * strideX) ] = 0.0;
					}
					x[ offsetX + (j * strideX) ] = 1.0;
					xj = 1.0;
					scale[ 0 ] = 0.0;
					xmax = 0.0;
				}

				// Update right-hand side with off-diagonal entries
				if ( xj > 1.0 ) {
					rec = 1.0 / xj;
					if ( CNORM[ offsetCNORM + (j * sc) ] > ( BIGNUM - xmax ) * rec ) {
						rec *= HALF;
						dscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
					}
				} else if ( xj * CNORM[ offsetCNORM + (j * sc) ] > ( BIGNUM - xmax ) ) {
					dscal( N, HALF, x, strideX, offsetX );
					scale[ 0 ] *= HALF;
				}

				if ( upper ) {
					if ( j > 0 ) {
						daxpy( j, -(x[ offsetX + (j * strideX) ] * tscal), A, sa1, offsetA + (j * sa2), x, strideX, offsetX );
						i = idamax( j, x, strideX, offsetX );
						xmax = Math.abs( x[ offsetX + (i * strideX) ] );
					}
				} else if ( j < N - 1 ) {
					daxpy( N - j - 1, -(x[ offsetX + (j * strideX) ] * tscal), A, sa1, offsetA + (( j + 1 ) * sa1) + (j * sa2), x, strideX, offsetX + (( j + 1 ) * strideX) );
					i = j + 1 + idamax( N - j - 1, x, strideX, offsetX + (( j + 1 ) * strideX) );
					xmax = Math.abs( x[ offsetX + (i * strideX) ] );
				}
			}
		} else {
			// Solve A^T * x = b (transpose)
			for ( j = jfirst; j !== jlast; j += jinc ) {
				xj = Math.abs( x[ offsetX + (j * strideX) ] );
				uscal = tscal;
				rec = 1.0 / maxnum( xmax, 1.0 );
				if ( CNORM[ offsetCNORM + (j * sc) ] > ( BIGNUM - xj ) * rec ) {
					rec *= HALF;
					if ( nounit ) {
						tjjs = A[ offsetA + (j * sa1) + (j * sa2) ] * tscal;
					} else {
						tjjs = tscal;
					}
					tjj = Math.abs( tjjs );
					if ( tjj > 1.0 ) {
						rec = minnum( 1.0, rec * tjj );
						uscal /= tjjs;
					}
					if ( rec < 1.0 ) {
						dscal( N, rec, x, strideX, offsetX );
						scale[ 0 ] *= rec;
						xmax *= rec;
					}
				}

				sumj = 0.0;
				if ( uscal === 1.0 ) {
					// No scaling needed for off-diagonal
					if ( upper ) {
						sumj = ddot( j, A, sa1, offsetA + (j * sa2), x, strideX, offsetX );
					} else if ( j < N - 1 ) {
						sumj = ddot( N - j - 1, A, sa1, offsetA + (( j + 1 ) * sa1) + (j * sa2), x, strideX, offsetX + (( j + 1 ) * strideX) );
					}
				} else if ( upper ) {
					// Scale each term individually
					for ( i = 0; i < j; i++ ) {
						sumj += ( A[ offsetA + (i * sa1) + (j * sa2) ] * uscal ) * x[ offsetX + (i * strideX) ];
					}
				} else if ( j < N - 1 ) {
					for ( i = j + 1; i < N; i++ ) {
						sumj += ( A[ offsetA + (i * sa1) + (j * sa2) ] * uscal ) * x[ offsetX + (i * strideX) ];
					}
				}

				if ( uscal === tscal ) {
					// No special diagonal scaling
					x[ offsetX + (j * strideX) ] -= sumj;
					xj = Math.abs( x[ offsetX + (j * strideX) ] );
					if ( nounit ) {
						tjjs = A[ offsetA + (j * sa1) + (j * sa2) ] * tscal;
					} else {
						tjjs = tscal;
						if ( tscal === 1.0 ) {
							// Unit diagonal, no division needed (label 150)
							xmax = maxnum( xmax, Math.abs( x[ offsetX + (j * strideX) ] ) );
							continue;
						}
					}

					tjj = Math.abs( tjjs );
					if ( tjj > SMLNUM ) {
						if ( tjj < 1.0 ) {
							if ( xj > tjj * BIGNUM ) {
								rec = 1.0 / xj;
								dscal( N, rec, x, strideX, offsetX );
								scale[ 0 ] *= rec;
								xmax *= rec;
							}
						}
						x[ offsetX + (j * strideX) ] /= tjjs;
					} else if ( tjj > 0.0 ) {
						if ( xj > tjj * BIGNUM ) {
							rec = ( tjj * BIGNUM ) / xj;
							dscal( N, rec, x, strideX, offsetX );
							scale[ 0 ] *= rec;
							xmax *= rec;
						}
						x[ offsetX + (j * strideX) ] /= tjjs;
					} else {
						// Singular
						for ( i = 0; i < N; i++ ) {
							x[ offsetX + (i * strideX) ] = 0.0;
						}
						x[ offsetX + (j * strideX) ] = 1.0;
						scale[ 0 ] = 0.0;
						xmax = 0.0;
					}
				} else {
					// uscal !== tscal: already divided
					x[ offsetX + (j * strideX) ] = (x[ offsetX + (j * strideX) ] / tjjs) - sumj;
				}
				xmax = maxnum( xmax, Math.abs( x[ offsetX + (j * strideX) ] ) );
			}
		}
		scale[ 0 ] /= tscal;
	}

	// Restore CNORM if it was scaled
	if ( tscal !== 1.0 ) {
		dscal( N, 1.0 / tscal, CNORM, sc, offsetCNORM );
	}

	return 0;
}


// EXPORTS //

export default dlatrs;
