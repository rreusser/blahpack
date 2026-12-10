/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var */

// MODULES //

import { maxnum } from '../../../util.js';
import dladiv from '../../dladiv/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;

// Machine constants (hoisted to module scope for performance)
const SMLNUM = TWO * dlamch( 'safe-minimum' );
const BIGNUM = ONE / SMLNUM;

// Lookup tables from Fortran DATA statements

// ZSWAP: whether to swap output rows after pivoting
const ZSWAP = [ false, false, true, true ];

// RSWAP: whether to swap RHS rows
const RSWAP = [ false, true, false, true ];

// IPIVOT(4,4) stored column-major (0-based indices)

// Fortran 1-based: 1,2,3,4 / 2,1,4,3 / 3,4,1,2 / 4,3,2,1

// JS 0-based:      0,1,2,3 / 1,0,3,2 / 2,3,0,1 / 3,2,1,0
const IPIVOT = [
	0,
	1,
	2,
	3,
	1,
	0,
	3,
	2,
	2,
	3,
	0,
	1,
	3,
	2,
	1,
	0
];


// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const P_DLALN2 = new Float64Array( 1 );
const Q_DLALN2 = new Float64Array( 1 );
const CR = new Float64Array( 4 );
const CI = new Float64Array( 4 );


// MAIN //

/**
* Solves a 1-by-1 or 2-by-2 linear system of equations of the specified form.
*
*   (ca·A  - w·D) · X = scale · B  (if ltrans = false)
*   (ca·Aᵀ - w·D) · X = scale · B  (if ltrans = true)
*
* where A is NA-by-NA (NA = 1 or 2), w = (wr, wi), D is an NA-by-NA
* diagonal matrix, and scale is chosen (0 < scale <= 1) to prevent overflow.
*
* @private
* @param {boolean} ltrans - if true, solve transposed system
* @param {NonNegativeInteger} na - order of A (1 or 2)
* @param {NonNegativeInteger} nw - 1 for real, 2 for complex system
* @param {number} smin - lower bound on singular values; clamped to machine threshold
* @param {number} ca - scalar multiplier for A
* @param {Float64Array} A - matrix A
* @param {integer} strideA1 - first dimension stride of A
* @param {integer} strideA2 - second dimension stride of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {number} d1 - D(1,1) diagonal element
* @param {number} d2 - D(2,2) diagonal element
* @param {Float64Array} B - right-hand side matrix
* @param {integer} strideB1 - first dimension stride of B
* @param {integer} strideB2 - second dimension stride of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {number} wr - real part of the scalar w
* @param {number} wi - imaginary part of the scalar w
* @param {Float64Array} X - output matrix (solution)
* @param {integer} strideX1 - first dimension stride of X
* @param {integer} strideX2 - second dimension stride of X
* @param {NonNegativeInteger} offsetX - starting index for X
* @param {Float64Array} scale - output (length-1 array): the scale factor that B must be multiplied by to insure that overflow does not occur when computing X
* @param {Float64Array} xnorm - output (length-1 array): the infinity-norm of X, when X is regarded as an NA x NW real matrix
* @returns {integer} status code (0 = success)
*/
function dlaln2( ltrans, na, nw, smin, ca, A, strideA1, strideA2, offsetA, d1, d2, B, strideB1, strideB2, offsetB, wr, wi, X, strideX1, strideX2, offsetX, scale, xnorm ) {
	const p = P_DLALN2;
	const q = Q_DLALN2;
	let u22abs, ur11r, ui11r, icmax, cnorm, bnorm, ur12s, ui12s;
	let info, temp, bbnd, cmax, ur11, ur12, ur22, ui11, ui12, ui22, cr21, cr22;
	let ci21, ci22, lr21, li21, br1, br2, bi1, bi2, xr1, xr2, xi1, xi2, csr;
	let csi, cr, ci, j;

	const smini = maxnum( smin, SMLNUM );
	info = 0;
	scale[ 0 ] = ONE;

	if ( na === 1 ) {
		// 1x1 system

		if ( nw === 1 ) {
			// Real 1x1: (ca*A(1,1) - wr*d1) * x = scale * b
			csr = ca * A[ offsetA ] - wr * d1;
			cnorm = Math.abs( csr );

			if ( cnorm < smini ) {
				csr = smini;
				cnorm = smini;
				info = 1;
			}

			bnorm = Math.abs( B[ offsetB ] );
			if ( cnorm < ONE && bnorm > ONE ) {
				if ( bnorm > BIGNUM * cnorm ) {
					scale[ 0 ] = ONE / bnorm;
				}
			}

			X[ offsetX ] = ( B[ offsetB ] * scale[ 0 ] ) / csr;
			xnorm[ 0 ] = Math.abs( X[ offsetX ] );
		} else {
			// Complex 1x1: (ca*A(1,1) - (wr + i*wi)*d1) * x = scale * b
			csr = ca * A[ offsetA ] - wr * d1;
			csi = -wi * d1;
			cnorm = Math.abs( csr ) + Math.abs( csi );

			if ( cnorm < smini ) {
				csr = smini;
				csi = ZERO;
				cnorm = smini;
				info = 1;
			}

			bnorm = Math.abs( B[ offsetB ] ) + Math.abs( B[ offsetB + strideB2 ] );
			if ( cnorm < ONE && bnorm > ONE ) {
				if ( bnorm > BIGNUM * cnorm ) {
					scale[ 0 ] = ONE / bnorm;
				}
			}

			dladiv( scale[ 0 ] * B[ offsetB ], scale[ 0 ] * B[ offsetB + strideB2 ], csr, csi, p, q );
			X[ offsetX ] = p[ 0 ];
			X[ offsetX + strideX2 ] = q[ 0 ];
			xnorm[ 0 ] = Math.abs( X[ offsetX ] ) + Math.abs( X[ offsetX + strideX2 ] );
		}
	} else {
		// 2x2 system

		// Build 2x2 coefficient matrix CR (real part), column-major: [cr11, cr21, cr12, cr22]
		cr = CR;
		cr[ 0 ] = ca * A[ offsetA ] - wr * d1;                              // CR(1,1)
		cr[ 3 ] = ca * A[ offsetA + strideA1 + strideA2 ] - wr * d2;        // CR(2,2)
		if ( ltrans ) {
			cr[ 2 ] = ca * A[ offsetA + strideA1 ];                          // CR(1,2) = ca*A(2,1)
			cr[ 1 ] = ca * A[ offsetA + strideA2 ];                          // CR(2,1) = ca*A(1,2)
		} else {
			cr[ 1 ] = ca * A[ offsetA + strideA1 ];                          // CR(2,1) = ca*A(2,1)
			cr[ 2 ] = ca * A[ offsetA + strideA2 ];                          // CR(1,2) = ca*A(1,2)
		}

		if ( nw === 1 ) {
			// Real 2x2 system

			cmax = ZERO;
			icmax = -1;

			for ( j = 0; j < 4; j++ ) {
				if ( Math.abs( cr[ j ] ) > cmax ) {
					cmax = Math.abs( cr[ j ] );
					icmax = j;
				}
			}

			// If all small, perturb and return
			if ( cmax < smini ) {
				bnorm = maxnum( Math.abs( B[ offsetB ] ), Math.abs( B[ offsetB + strideB1 ] ) );
				if ( smini < ONE && bnorm > ONE ) {
					if ( bnorm > BIGNUM * smini ) {
						scale[ 0 ] = ONE / bnorm;
					}
				}
				temp = scale[ 0 ] / smini;
				X[ offsetX ] = temp * B[ offsetB ];
				X[ offsetX + strideX1 ] = temp * B[ offsetB + strideB1 ];
				xnorm[ 0 ] = temp * bnorm;
				info = 1;
				return info;
			}

			// Gaussian elimination with complete pivoting
			ur11 = cr[ icmax ];
			cr21 = cr[ IPIVOT[ 1 + icmax * 4 ] ];
			ur12 = cr[ IPIVOT[ 2 + icmax * 4 ] ];
			cr22 = cr[ IPIVOT[ 3 + icmax * 4 ] ];
			ur11r = ONE / ur11;
			lr21 = ur11r * cr21;
			ur22 = cr22 - ur12 * lr21;

			if ( Math.abs( ur22 ) < smini ) {
				ur22 = smini;
				info = 1;
			}
			if ( RSWAP[ icmax ] ) {
				br1 = B[ offsetB + strideB1 ];
				br2 = B[ offsetB ];
			} else {
				br1 = B[ offsetB ];
				br2 = B[ offsetB + strideB1 ];
			}
			br2 -= lr21 * br1;
			bbnd = maxnum( Math.abs( br1 * ( ur22 * ur11r ) ), Math.abs( br2 ) );
			if ( bbnd > ONE && Math.abs( ur22 ) < ONE ) {
				if ( bbnd >= BIGNUM * Math.abs( ur22 ) ) {
					scale[ 0 ] = ONE / bbnd;
				}
			}

			xr2 = ( br2 * scale[ 0 ] ) / ur22;
			xr1 = ( scale[ 0 ] * br1 ) * ur11r - xr2 * ( ur11r * ur12 );
			if ( ZSWAP[ icmax ] ) {
				X[ offsetX ] = xr2;
				X[ offsetX + strideX1 ] = xr1;
			} else {
				X[ offsetX ] = xr1;
				X[ offsetX + strideX1 ] = xr2;
			}
			xnorm[ 0 ] = maxnum( Math.abs( xr1 ), Math.abs( xr2 ) );

			// Further scaling if needed
			if ( xnorm[ 0 ] > ONE && cmax > ONE ) {
				if ( xnorm[ 0 ] > BIGNUM / cmax ) {
					temp = cmax / BIGNUM;
					X[ offsetX ] = temp * X[ offsetX ];
					X[ offsetX + strideX1 ] = temp * X[ offsetX + strideX1 ];
					xnorm[ 0 ] = temp * xnorm[ 0 ];
					scale[ 0 ] = temp * scale[ 0 ];
				}
			}
		} else {
			// Complex 2x2 system

			ci = CI;
			ci[ 0 ] = -wi * d1;   // CI(1,1)
			ci[ 1 ] = ZERO;       // CI(2,1)
			ci[ 2 ] = ZERO;       // CI(1,2)
			ci[ 3 ] = -wi * d2;   // CI(2,2)

			cmax = ZERO;
			icmax = -1;

			for ( j = 0; j < 4; j++ ) {
				if ( Math.abs( cr[ j ] ) + Math.abs( ci[ j ] ) > cmax ) {
					cmax = Math.abs( cr[ j ] ) + Math.abs( ci[ j ] );
					icmax = j;
				}
			}

			// If all small, perturb and return
			if ( cmax < smini ) {
				bnorm = maxnum(Math.abs( B[ offsetB ] ) + Math.abs( B[ offsetB + strideB2 ] ), Math.abs( B[ offsetB + strideB1 ] ) + Math.abs( B[ offsetB + strideB1 + strideB2 ] ));
				if ( smini < ONE && bnorm > ONE ) {
					if ( bnorm > BIGNUM * smini ) {
						scale[ 0 ] = ONE / bnorm;
					}
				}
				temp = scale[ 0 ] / smini;
				X[ offsetX ] = temp * B[ offsetB ];
				X[ offsetX + strideX1 ] = temp * B[ offsetB + strideB1 ];
				X[ offsetX + strideX2 ] = temp * B[ offsetB + strideB2 ];
				X[ offsetX + strideX1 + strideX2 ] = temp * B[ offsetB + strideB1 + strideB2 ];
				xnorm[ 0 ] = temp * bnorm;
				info = 1;
				return info;
			}

			// Gaussian elimination with complete pivoting (complex)
			ur11 = cr[ icmax ];
			ui11 = ci[ icmax ];
			cr21 = cr[ IPIVOT[ 1 + icmax * 4 ] ];
			ci21 = ci[ IPIVOT[ 1 + icmax * 4 ] ];
			ur12 = cr[ IPIVOT[ 2 + icmax * 4 ] ];
			ui12 = ci[ IPIVOT[ 2 + icmax * 4 ] ];
			cr22 = cr[ IPIVOT[ 3 + icmax * 4 ] ];
			ci22 = ci[ IPIVOT[ 3 + icmax * 4 ] ];

			if ( icmax === 0 || icmax === 3 ) {
				// Off-diag of D is real
				if ( Math.abs( ur11 ) > Math.abs( ui11 ) ) {
					temp = ui11 / ur11;
					ur11r = ONE / ( ur11 * ( ONE + temp * temp ) );
					ui11r = -temp * ur11r;
				} else {
					temp = ur11 / ui11;
					ui11r = -ONE / ( ui11 * ( ONE + temp * temp ) );
					ur11r = -temp * ui11r;
				}
				lr21 = cr21 * ur11r;
				li21 = cr21 * ui11r;
				ur12s = ur12 * ur11r;
				ui12s = ur12 * ui11r;
				ur22 = cr22 - ur12 * lr21;
				ui22 = ci22 - ur12 * li21;
			} else {
				// Off-diag of D is pure imaginary
				ur11r = ONE / ur11;
				ui11r = ZERO;
				lr21 = cr21 * ur11r;
				li21 = ci21 * ur11r;
				ur12s = ur12 * ur11r;
				ui12s = ui12 * ur11r;
				ur22 = cr22 - ur12 * lr21 + ui12 * li21;
				ui22 = -ur12 * li21 - ui12 * lr21;
			}

			u22abs = Math.abs( ur22 ) + Math.abs( ui22 );

			if ( u22abs < smini ) {
				ur22 = smini;
				ui22 = ZERO;
				info = 1;
			}
			if ( RSWAP[ icmax ] ) {
				br2 = B[ offsetB ];
				br1 = B[ offsetB + strideB1 ];
				bi2 = B[ offsetB + strideB2 ];
				bi1 = B[ offsetB + strideB1 + strideB2 ];
			} else {
				br1 = B[ offsetB ];
				br2 = B[ offsetB + strideB1 ];
				bi1 = B[ offsetB + strideB2 ];
				bi2 = B[ offsetB + strideB1 + strideB2 ];
			}
			br2 = br2 - lr21 * br1 + li21 * bi1;
			bi2 = bi2 - li21 * br1 - lr21 * bi1;
			bbnd = maxnum(( Math.abs( br1 ) + Math.abs( bi1 ) ) * ( u22abs * ( Math.abs( ur11r ) + Math.abs( ui11r ) ) ), Math.abs( br2 ) + Math.abs( bi2 ));
			if ( bbnd > ONE && u22abs < ONE ) {
				if ( bbnd >= BIGNUM * u22abs ) {
					scale[ 0 ] = ONE / bbnd;
					br1 = scale[ 0 ] * br1;
					bi1 = scale[ 0 ] * bi1;
					br2 = scale[ 0 ] * br2;
					bi2 = scale[ 0 ] * bi2;
				}
			}

			dladiv( br2, bi2, ur22, ui22, p, q );
			xr2 = p[ 0 ];
			xi2 = q[ 0 ];
			xr1 = ur11r * br1 - ui11r * bi1 - ur12s * xr2 + ui12s * xi2;
			xi1 = ui11r * br1 + ur11r * bi1 - ui12s * xr2 - ur12s * xi2;
			if ( ZSWAP[ icmax ] ) {
				X[ offsetX ] = xr2;
				X[ offsetX + strideX1 ] = xr1;
				X[ offsetX + strideX2 ] = xi2;
				X[ offsetX + strideX1 + strideX2 ] = xi1;
			} else {
				X[ offsetX ] = xr1;
				X[ offsetX + strideX1 ] = xr2;
				X[ offsetX + strideX2 ] = xi1;
				X[ offsetX + strideX1 + strideX2 ] = xi2;
			}
			xnorm[ 0 ] = maxnum( Math.abs( xr1 ) + Math.abs( xi1 ), Math.abs( xr2 ) + Math.abs( xi2 ) );

			// Further scaling if needed
			if ( xnorm[ 0 ] > ONE && cmax > ONE ) {
				if ( xnorm[ 0 ] > BIGNUM / cmax ) {
					temp = cmax / BIGNUM;
					X[ offsetX ] = temp * X[ offsetX ];
					X[ offsetX + strideX1 ] = temp * X[ offsetX + strideX1 ];
					X[ offsetX + strideX2 ] = temp * X[ offsetX + strideX2 ];
					X[ offsetX + strideX1 + strideX2 ] = temp * X[ offsetX + strideX1 + strideX2 ];
					xnorm[ 0 ] = temp * xnorm[ 0 ];
					scale[ 0 ] = temp * scale[ 0 ];
				}
			}
		}
	}

	return info;
}


// EXPORTS //

export default dlaln2;
