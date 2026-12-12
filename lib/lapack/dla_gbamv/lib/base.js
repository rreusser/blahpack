/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth, camelcase */

// MODULES //

import { copysign } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const SAFMIN = dlamch( 'safe-minimum' );


// MAIN //

/**
* Computes a matrix-vector product `y := alpha*|A|*|x| + beta*|y|` (or the transposed variant) using a general band matrix to calculate error bounds.
*
* ## Notes
*
* -   The band storage follows the same convention as `dgbmv`: element `A(i,j)` of the full matrix (0-based) is located at band-storage row `ku+i-j`, column `j`, i.e. at offset `offsetAB + (ku+i-j)*strideAB1 + j*strideAB2`.
* -   To protect against underflow during evaluation, components in the resulting vector are perturbed away from zero by `(N+1)` times the underflow threshold. "Symbolically" zero components (all multiplications involved in computing an entry have at least one zero multiplicand) are not perturbed.
*
* @private
* @param {TransposeOperation} trans - specifies whether `A` should be transposed (`'no-transpose'` or `'transpose'`)
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {NonNegativeInteger} N - number of columns of `A`
* @param {NonNegativeInteger} kl - number of sub-diagonals
* @param {NonNegativeInteger} ku - number of super-diagonals
* @param {number} alpha - scalar constant
* @param {Float64Array} AB - banded input matrix
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Float64Array} x - input vector
* @param {integer} strideX - stride length for `x`
* @param {NonNegativeInteger} offsetX - starting index for `x`
* @param {number} beta - scalar constant
* @param {Float64Array} y - input/output vector
* @param {integer} strideY - stride length for `y`
* @param {NonNegativeInteger} offsetY - starting index for `y`
* @returns {Float64Array} `y`
*/
function dla_gbamv( trans, M, N, kl, ku, alpha, AB, strideAB1, strideAB2, offsetAB, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let symbZero, temp, lenx, leny, yiy, iy, jx, ia, j0, j1, i, j;

	// Quick return if possible...
	if ( M === 0 || N === 0 || ( alpha === 0.0 && beta === 1.0 ) ) {
		return y;
	}
	const noTrans = ( trans === 'no-transpose' );
	if ( noTrans ) {
		lenx = N;
		leny = M;
	} else {
		lenx = M;
		leny = N;
	}
	const sab1 = strideAB1;
	const sab2 = strideAB2;

	// Set SAFE1 to be the underflow threshold times the number of additions in each row...
	const safe1 = ( N + 1 ) * SAFMIN;

	iy = offsetY;
	if ( strideX === 1 ) {
		// Unit-stride branch: x is indexed by the matrix column index j
		// (mirrors Fortran's `X(J)` in the INCX=1 branch).
		if ( noTrans ) {
			// Form y := alpha*|A|*|x| + beta*|y|
			for ( i = 0; i < leny; i++ ) {
				if ( beta === 0.0 ) {
					symbZero = true;
					y[ iy ] = 0.0;
				} else if ( y[ iy ] === 0.0 ) {
					symbZero = true;
				} else {
					symbZero = false;
					y[ iy ] = beta * Math.abs( y[ iy ] );
				}
				if ( alpha !== 0.0 ) {
					j0 = ( i - kl < 0 ) ? 0 : i - kl;
					j1 = ( i + ku < lenx - 1 ) ? i + ku : lenx - 1;
					for ( j = j0; j <= j1; j++ ) {
						// A(i,j) at band offset (ku+i-j, j):
						ia = offsetAB + ( ( ku + i - j ) * sab1 ) + ( j * sab2 );
						temp = Math.abs( AB[ ia ] );
						jx = offsetX + j;
						symbZero = symbZero && ( x[ jx ] === 0.0 || temp === 0.0 );
						y[ iy ] += alpha * Math.abs( x[ jx ] ) * temp;
					}
				}
				if ( !symbZero ) {
					yiy = y[ iy ];
					y[ iy ] = yiy + copysign( safe1, yiy );
				}
				iy += strideY;
			}
		} else {
			// Form y := alpha*|A^T|*|x| + beta*|y|
			for ( i = 0; i < leny; i++ ) {
				if ( beta === 0.0 ) {
					symbZero = true;
					y[ iy ] = 0.0;
				} else if ( y[ iy ] === 0.0 ) {
					symbZero = true;
				} else {
					symbZero = false;
					y[ iy ] = beta * Math.abs( y[ iy ] );
				}
				if ( alpha !== 0.0 ) {
					j0 = ( i - kl < 0 ) ? 0 : i - kl;
					j1 = ( i + ku < lenx - 1 ) ? i + ku : lenx - 1;
					for ( j = j0; j <= j1; j++ ) {
						// Mirrors Fortran AB(KE-I+J, I) with KE = KL+1.
						ia = offsetAB + ( ( kl + j - i ) * sab1 ) + ( i * sab2 );
						temp = Math.abs( AB[ ia ] );
						jx = offsetX + j;
						symbZero = symbZero && ( x[ jx ] === 0.0 || temp === 0.0 );
						y[ iy ] += alpha * Math.abs( x[ jx ] ) * temp;
					}
				}
				if ( !symbZero ) {
					yiy = y[ iy ];
					y[ iy ] = yiy + copysign( safe1, yiy );
				}
				iy += strideY;
			}
		}
	} else if ( noTrans ) {
		// Non-unit-stride, no transpose. The reference resets `JX = KX` on every row, so a row whose band starts at column j0 > 0 reads x from its first element instead of element j0; x is read at element j here, as in the unit-stride branch (ticket 0005).
		for ( i = 0; i < leny; i++ ) {
			if ( beta === 0.0 ) {
				symbZero = true;
				y[ iy ] = 0.0;
			} else if ( y[ iy ] === 0.0 ) {
				symbZero = true;
			} else {
				symbZero = false;
				y[ iy ] = beta * Math.abs( y[ iy ] );
			}
			if ( alpha !== 0.0 ) {
				j0 = ( i - kl < 0 ) ? 0 : i - kl;
				j1 = ( i + ku < lenx - 1 ) ? i + ku : lenx - 1;
				jx = offsetX + ( j0 * strideX );
				for ( j = j0; j <= j1; j++ ) {
					ia = offsetAB + ( ( ku + i - j ) * sab1 ) + ( j * sab2 );
					temp = Math.abs( AB[ ia ] );
					symbZero = symbZero && ( x[ jx ] === 0.0 || temp === 0.0 );
					y[ iy ] += alpha * Math.abs( x[ jx ] ) * temp;
					jx += strideX;
				}
			}
			if ( !symbZero ) {
				yiy = y[ iy ];
				y[ iy ] = yiy + copysign( safe1, yiy );
			}
			iy += strideY;
		}
	} else {
		// Non-unit-stride, transpose.
		for ( i = 0; i < leny; i++ ) {
			if ( beta === 0.0 ) {
				symbZero = true;
				y[ iy ] = 0.0;
			} else if ( y[ iy ] === 0.0 ) {
				symbZero = true;
			} else {
				symbZero = false;
				y[ iy ] = beta * Math.abs( y[ iy ] );
			}
			if ( alpha !== 0.0 ) {
				j0 = ( i - kl < 0 ) ? 0 : i - kl;
				j1 = ( i + ku < lenx - 1 ) ? i + ku : lenx - 1;
				jx = offsetX + ( j0 * strideX );
				for ( j = j0; j <= j1; j++ ) {
					ia = offsetAB + ( ( kl + j - i ) * sab1 ) + ( i * sab2 );
					temp = Math.abs( AB[ ia ] );
					symbZero = symbZero && ( x[ jx ] === 0.0 || temp === 0.0 );
					y[ iy ] += alpha * Math.abs( x[ jx ] ) * temp;
					jx += strideX;
				}
			}
			if ( !symbZero ) {
				yiy = y[ iy ];
				y[ iy ] = yiy + copysign( safe1, yiy );
			}
			iy += strideY;
		}
	}
	return y;
}


// EXPORTS //

export default dla_gbamv;
