/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines, max-lines-per-function, max-params, max-statements, max-depth */

// MODULES //

import { reinterpret, real, imag } from '../../../util.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// Strip of the K loop for the no-transpose tile, in steps; W holds TEMP1 and TEMP2 of two columns of C at each step of one strip (fixed size, not workspace):
const KB = 256;
const W = new Float64Array( 8 * KB );

// Below this order (measured crossover) the no-transpose update takes the reference's untiled loop, which is faster there:
const SMALL = 28;


// FUNCTIONS //

/**
* Applies the reference no-transpose rank-1 updates to the off-diagonal entries `C(i,jj)`, `i0 <= i < i1`, for the steps `l0 <= l < l1`, in the reference's order: `TEMP1 = alpha*conj(B(jj,l))`, `TEMP2 = conj(alpha*A(jj,l))`, `C(i,jj) = ( C(i,jj) + A(i,l)*TEMP1 ) + B(i,l)*TEMP2`, skipping a step whose `A(jj,l)` and `B(jj,l)` are both zero.
*
* @private
* @param {number} jj - column index of `C` (0-based)
* @param {number} i0 - first row (0-based)
* @param {number} i1 - one past the last row; the rows must exclude `jj`
* @param {number} l0 - first step (0-based)
* @param {number} l1 - one past the last step
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Float64Array} vA - `A` as doubles
* @param {integer} sa1 - first-dimension stride of `A` (in doubles)
* @param {integer} sa2 - second-dimension stride of `A` (in doubles)
* @param {NonNegativeInteger} oA - offset of `A` (in doubles)
* @param {Float64Array} vB - `B` as doubles
* @param {integer} sb1 - first-dimension stride of `B` (in doubles)
* @param {integer} sb2 - second-dimension stride of `B` (in doubles)
* @param {NonNegativeInteger} oB - offset of `B` (in doubles)
* @param {Float64Array} vC - `C` as doubles
* @param {integer} sc1 - first-dimension stride of `C` (in doubles)
* @param {integer} sc2 - second-dimension stride of `C` (in doubles)
* @param {NonNegativeInteger} oC - offset of `C` (in doubles)
*/
function column( jj, i0, i1, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC ) {
	let t1R, t1I, t2R, t2I, ajR, ajI, bjR, bjI, aiR, aiI, biR, biI;
	let ia, ib, ic, i, l;
	for ( l = l0; l < l1; l++ ) {
		ia = oA + ( jj * sa1 ) + ( l * sa2 );
		ib = oB + ( jj * sb1 ) + ( l * sb2 );
		ajR = vA[ ia ];
		ajI = vA[ ia + 1 ];
		bjR = vB[ ib ];
		bjI = vB[ ib + 1 ];
		if ( ajR !== 0.0 || ajI !== 0.0 || bjR !== 0.0 || bjI !== 0.0 ) {
			t1R = ( alphaR * bjR ) - ( alphaI * -bjI );
			t1I = ( alphaR * -bjI ) + ( alphaI * bjR );
			t2R = ( alphaR * ajR ) - ( alphaI * ajI );
			t2I = -( ( alphaR * ajI ) + ( alphaI * ajR ) );
			ic = oC + ( i0 * sc1 ) + ( jj * sc2 );
			ia = oA + ( i0 * sa1 ) + ( l * sa2 );
			ib = oB + ( i0 * sb1 ) + ( l * sb2 );
			for ( i = i0; i < i1; i++ ) {
				aiR = vA[ ia ];
				aiI = vA[ ia + 1 ];
				biR = vB[ ib ];
				biI = vB[ ib + 1 ];
				vC[ ic ] = ( vC[ ic ] + ( ( aiR * t1R ) - ( aiI * t1I ) ) ) + ( ( biR * t2R ) - ( biI * t2I ) );
				vC[ ic + 1 ] = ( vC[ ic + 1 ] + ( ( aiR * t1I ) + ( aiI * t1R ) ) ) + ( ( biR * t2I ) + ( biI * t2R ) );
				ic += sc1;
				ia += sa1;
				ib += sb1;
			}
		}
	}
}

/**
* Stores TEMP1 and TEMP2 of columns `j` and `j+1` of `C` for the steps `l0 <= l < l1` in `W` (`W[8m..8m+7]` = TEMP1(j), TEMP2(j), TEMP1(j+1), TEMP2(j+1) at step `l0+m`).
*
* @private
* @param {number} j - first column (0-based)
* @param {number} l0 - first step
* @param {number} l1 - one past the last step
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Float64Array} vA - `A` as doubles
* @param {integer} sa1 - first-dimension stride of `A` (in doubles)
* @param {integer} sa2 - second-dimension stride of `A` (in doubles)
* @param {NonNegativeInteger} oA - offset of `A` (in doubles)
* @param {Float64Array} vB - `B` as doubles
* @param {integer} sb1 - first-dimension stride of `B` (in doubles)
* @param {integer} sb2 - second-dimension stride of `B` (in doubles)
* @param {NonNegativeInteger} oB - offset of `B` (in doubles)
* @returns {boolean} whether some step has `A(j,l)` and `B(j,l)` (or `A(j+1,l)` and `B(j+1,l)`) both zero, which the reference skips
*/
function fill( j, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB ) {
	let skip, ajR, ajI, bjR, bjI, ia, ib, q, c, l;
	skip = false;
	for ( c = 0; c < 2; c++ ) {
		ia = oA + ( ( j + c ) * sa1 ) + ( l0 * sa2 );
		ib = oB + ( ( j + c ) * sb1 ) + ( l0 * sb2 );
		q = 4 * c;
		for ( l = l0; l < l1; l++ ) {
			ajR = vA[ ia ];
			ajI = vA[ ia + 1 ];
			bjR = vB[ ib ];
			bjI = vB[ ib + 1 ];
			if ( ajR === 0.0 && ajI === 0.0 && bjR === 0.0 && bjI === 0.0 ) {
				skip = true;
			}
			W[ q ] = ( alphaR * bjR ) - ( alphaI * -bjI );
			W[ q + 1 ] = ( alphaR * -bjI ) + ( alphaI * bjR );
			W[ q + 2 ] = ( alphaR * ajR ) - ( alphaI * ajI );
			W[ q + 3 ] = -( ( alphaR * ajI ) + ( alphaI * ajR ) );
			ia += sa2;
			ib += sb2;
			q += 8;
		}
	}
	return skip;
}

/**
* Updates the 2x2 block of `C` at `pc` (rows `i`, `i+1`; columns `j`, `j+1`) over the steps of the strip held in `W`, in the reference's order per entry: `c = ( c + A(i,l)*TEMP1 ) + B(i,l)*TEMP2`.
*
* @private
* @param {integer} pc - index of `C(i,j)` in `vC`
* @param {integer} pa - index of `A(i,l0)` in `vA`
* @param {integer} pb - index of `B(i,l0)` in `vB`
* @param {integer} n - number of steps in the strip
* @param {Float64Array} vA - `A` as doubles
* @param {integer} sa1 - first-dimension stride of `A` (in doubles)
* @param {integer} sa2 - second-dimension stride of `A` (in doubles)
* @param {Float64Array} vB - `B` as doubles
* @param {integer} sb1 - first-dimension stride of `B` (in doubles)
* @param {integer} sb2 - second-dimension stride of `B` (in doubles)
* @param {Float64Array} vC - `C` as doubles
* @param {integer} sc1 - first-dimension stride of `C` (in doubles)
* @param {integer} sc2 - second-dimension stride of `C` (in doubles)
*/
function tile( pc, pa, pb, n, vA, sa1, sa2, vB, sb1, sb2, vC, sc1, sc2 ) {
	let c00R, c00I, c10R, c10I, c01R, c01I, c11R, c11I;
	let a0R, a0I, a1R, a1I, b0R, b0I, b1R, b1I;
	let uR, uI, vR, vI, pw, m;
	c00R = vC[ pc ];
	c00I = vC[ pc + 1 ];
	c10R = vC[ pc + sc1 ];
	c10I = vC[ pc + sc1 + 1 ];
	c01R = vC[ pc + sc2 ];
	c01I = vC[ pc + sc2 + 1 ];
	c11R = vC[ pc + sc1 + sc2 ];
	c11I = vC[ pc + sc1 + sc2 + 1 ];
	pw = 0;
	for ( m = 0; m < n; m++ ) {
		a0R = vA[ pa ];
		a0I = vA[ pa + 1 ];
		a1R = vA[ pa + sa1 ];
		a1I = vA[ pa + sa1 + 1 ];
		b0R = vB[ pb ];
		b0I = vB[ pb + 1 ];
		b1R = vB[ pb + sb1 ];
		b1I = vB[ pb + sb1 + 1 ];
		uR = W[ pw ];
		uI = W[ pw + 1 ];
		vR = W[ pw + 2 ];
		vI = W[ pw + 3 ];
		c00R = ( c00R + ( ( a0R * uR ) - ( a0I * uI ) ) ) + ( ( b0R * vR ) - ( b0I * vI ) );
		c00I = ( c00I + ( ( a0R * uI ) + ( a0I * uR ) ) ) + ( ( b0R * vI ) + ( b0I * vR ) );
		c10R = ( c10R + ( ( a1R * uR ) - ( a1I * uI ) ) ) + ( ( b1R * vR ) - ( b1I * vI ) );
		c10I = ( c10I + ( ( a1R * uI ) + ( a1I * uR ) ) ) + ( ( b1R * vI ) + ( b1I * vR ) );
		uR = W[ pw + 4 ];
		uI = W[ pw + 5 ];
		vR = W[ pw + 6 ];
		vI = W[ pw + 7 ];
		c01R = ( c01R + ( ( a0R * uR ) - ( a0I * uI ) ) ) + ( ( b0R * vR ) - ( b0I * vI ) );
		c01I = ( c01I + ( ( a0R * uI ) + ( a0I * uR ) ) ) + ( ( b0R * vI ) + ( b0I * vR ) );
		c11R = ( c11R + ( ( a1R * uR ) - ( a1I * uI ) ) ) + ( ( b1R * vR ) - ( b1I * vI ) );
		c11I = ( c11I + ( ( a1R * uI ) + ( a1I * uR ) ) ) + ( ( b1R * vI ) + ( b1I * vR ) );
		pa += sa2;
		pb += sb2;
		pw += 8;
	}
	vC[ pc ] = c00R;
	vC[ pc + 1 ] = c00I;
	vC[ pc + sc1 ] = c10R;
	vC[ pc + sc1 + 1 ] = c10I;
	vC[ pc + sc2 ] = c01R;
	vC[ pc + sc2 + 1 ] = c01I;
	vC[ pc + sc1 + sc2 ] = c11R;
	vC[ pc + sc1 + sc2 + 1 ] = c11I;
}

/**
* Computes the no-transpose update for a small `N` with the reference's loop: for each column, the beta pass, then a rank-1 update per step `l` (skipped when `A(j,l)` and `B(j,l)` are both zero), the diagonal real.
*
* @private
* @param {boolean} upper - whether the upper triangle of `C` is referenced
* @param {NonNegativeInteger} N - order of `C`
* @param {PositiveInteger} K - number of columns of `A` and `B`
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Float64Array} vA - `A` as doubles
* @param {integer} sa1 - first-dimension stride of `A` (in doubles)
* @param {integer} sa2 - second-dimension stride of `A` (in doubles)
* @param {NonNegativeInteger} oA - offset of `A` (in doubles)
* @param {Float64Array} vB - `B` as doubles
* @param {integer} sb1 - first-dimension stride of `B` (in doubles)
* @param {integer} sb2 - second-dimension stride of `B` (in doubles)
* @param {NonNegativeInteger} oB - offset of `B` (in doubles)
* @param {number} beta - real scalar multiplier for `C`
* @param {Float64Array} vC - `C` as doubles
* @param {integer} sc1 - first-dimension stride of `C` (in doubles)
* @param {integer} sc2 - second-dimension stride of `C` (in doubles)
* @param {NonNegativeInteger} oC - offset of `C` (in doubles)
*/
function small( upper, N, K, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, beta, vC, sc1, sc2, oC ) {
	let t1R, t1I, t2R, t2I, ajR, ajI, bjR, bjI, aiR, aiI, biR, biI, ia, ib, ic, i0, i1, r0, r1, x, y, i, j, l;
	for ( j = 0; j < N; j++ ) {
		// Off-diagonal rows of column j:
		r0 = ( upper ) ? 0 : j + 1;
		r1 = ( upper ) ? j : N;
		if ( beta === 0.0 ) {
			i0 = ( upper ) ? 0 : j;
			i1 = ( upper ) ? j + 1 : N;
			ic = oC + ( i0 * sc1 ) + ( j * sc2 );
			for ( i = i0; i < i1; i++ ) {
				vC[ ic ] = 0.0;
				vC[ ic + 1 ] = 0.0;
				ic += sc1;
			}
		} else if ( beta === 1.0 ) {
			vC[ oC + ( j * sc1 ) + ( j * sc2 ) + 1 ] = 0.0;
		} else {
			ic = oC + ( j * sc1 ) + ( j * sc2 );
			vC[ ic ] *= beta;
			vC[ ic + 1 ] = 0.0;
			ic = oC + ( r0 * sc1 ) + ( j * sc2 );
			for ( i = r0; i < r1; i++ ) {
				x = vC[ ic ];
				y = vC[ ic + 1 ];
				vC[ ic ] = mixed.rmulRe( beta, x, y );
				vC[ ic + 1 ] = mixed.rmulIm( beta, x, y );
				ic += sc1;
			}
		}
		for ( l = 0; l < K; l++ ) {
			ia = oA + ( j * sa1 ) + ( l * sa2 );
			ib = oB + ( j * sb1 ) + ( l * sb2 );
			ajR = vA[ ia ];
			ajI = vA[ ia + 1 ];
			bjR = vB[ ib ];
			bjI = vB[ ib + 1 ];
			if ( ajR !== 0.0 || ajI !== 0.0 || bjR !== 0.0 || bjI !== 0.0 ) {
				t1R = ( alphaR * bjR ) - ( alphaI * -bjI );
				t1I = ( alphaR * -bjI ) + ( alphaI * bjR );
				t2R = ( alphaR * ajR ) - ( alphaI * ajI );
				t2I = -( ( alphaR * ajI ) + ( alphaI * ajR ) );
				ic = oC + ( j * sc1 ) + ( j * sc2 );
				vC[ ic ] += ( ( ajR * t1R ) - ( ajI * t1I ) ) + ( ( bjR * t2R ) - ( bjI * t2I ) ); // the imaginary part is already zero
				ic = oC + ( r0 * sc1 ) + ( j * sc2 );
				ia = oA + ( r0 * sa1 ) + ( l * sa2 );
				ib = oB + ( r0 * sb1 ) + ( l * sb2 );
				for ( i = r0; i < r1; i++ ) {
					aiR = vA[ ia ];
					aiI = vA[ ia + 1 ];
					biR = vB[ ib ];
					biI = vB[ ib + 1 ];
					vC[ ic ] = ( vC[ ic ] + ( ( aiR * t1R ) - ( aiI * t1I ) ) ) + ( ( biR * t2R ) - ( biI * t2I ) );
					vC[ ic + 1 ] = ( vC[ ic + 1 ] + ( ( aiR * t1I ) + ( aiI * t1R ) ) ) + ( ( biR * t2I ) + ( biI * t2R ) );
					ic += sc1;
					ia += sa1;
					ib += sb1;
				}
			}
		}
	}
}

/**
* Computes the no-transpose update `C := alpha*A*B^H + conj(alpha)*B*A^H + beta*C` over one triangle (`alpha` nonzero, `K >= 1`) in the reference's per-entry order, with 2x2 complex register tiles.
*
* The beta pass and the diagonal come first, in the reference's order. A non-finite diagonal (or alpha) means a non-finite value in `A`, `B` or `C`, or an overflow: the off-diagonal entries then take the reference's column loop. Otherwise each 2x2 tile keeps its four entries in registers over a strip of the K loop, starting from `C`, and adds the two products of each step in the reference's order. A strip in which a column has a step with `A(j,l)` and `B(j,l)` both zero, which the reference skips, takes the reference's column loop for that column pair.
*
* @private
* @param {boolean} upper - whether the upper triangle of `C` is referenced
* @param {NonNegativeInteger} N - order of `C`
* @param {PositiveInteger} K - number of columns of `A` and `B`
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Float64Array} vA - `A` as doubles
* @param {integer} sa1 - first-dimension stride of `A` (in doubles)
* @param {integer} sa2 - second-dimension stride of `A` (in doubles)
* @param {NonNegativeInteger} oA - offset of `A` (in doubles)
* @param {Float64Array} vB - `B` as doubles
* @param {integer} sb1 - first-dimension stride of `B` (in doubles)
* @param {integer} sb2 - second-dimension stride of `B` (in doubles)
* @param {NonNegativeInteger} oB - offset of `B` (in doubles)
* @param {number} beta - real scalar multiplier for `C`
* @param {Float64Array} vC - `C` as doubles
* @param {integer} sc1 - first-dimension stride of `C` (in doubles)
* @param {integer} sc2 - second-dimension stride of `C` (in doubles)
* @param {NonNegativeInteger} oC - offset of `C` (in doubles)
*/
function notrans( upper, N, K, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, beta, vC, sc1, sc2, oC ) {
	let t1R, t1I, t2R, t2I, ajR, ajI, bjR, bjI, chk, nb, ia, ib, ic, tt, i0, i1, l0, l1, x, y, i, j, l;

	// Beta pass: C := beta*C, the diagonal real (DBLE)...
	for ( j = 0; j < N; j++ ) {
		i0 = ( upper ) ? 0 : j;
		i1 = ( upper ) ? j + 1 : N;
		ic = oC + ( i0 * sc1 ) + ( j * sc2 );
		for ( i = i0; i < i1; i++ ) {
			if ( beta === 0.0 ) {
				vC[ ic ] = 0.0;
				vC[ ic + 1 ] = 0.0;
			} else if ( i === j ) {
				if ( beta !== 1.0 ) {
					vC[ ic ] *= beta;
				}
				vC[ ic + 1 ] = 0.0;
			} else if ( beta !== 1.0 ) {
				x = vC[ ic ];
				y = vC[ ic + 1 ];
				vC[ ic ] = mixed.rmulRe( beta, x, y );
				vC[ ic + 1 ] = mixed.rmulIm( beta, x, y );
			}
			ic += sc1;
		}
	}

	// Diagonal: C(j,j) = DBLE(C(j,j)) + DBLE( A(j,l)*TEMP1 + B(j,l)*TEMP2 ) at each step not skipped; a non-finite result flags a non-finite value in a row of A or B (ticket 0156)...
	chk = 0.0;
	for ( j = 0; j < N; j++ ) {
		ic = oC + ( j * sc1 ) + ( j * sc2 );
		ia = oA + ( j * sa1 );
		ib = oB + ( j * sb1 );
		tt = vC[ ic ];
		for ( l = 0; l < K; l++ ) {
			ajR = vA[ ia ];
			ajI = vA[ ia + 1 ];
			bjR = vB[ ib ];
			bjI = vB[ ib + 1 ];
			if ( ajR !== 0.0 || ajI !== 0.0 || bjR !== 0.0 || bjI !== 0.0 ) {
				t1R = ( alphaR * bjR ) - ( alphaI * -bjI );
				t1I = ( alphaR * -bjI ) + ( alphaI * bjR );
				t2R = ( alphaR * ajR ) - ( alphaI * ajI );
				t2I = -( ( alphaR * ajI ) + ( alphaI * ajR ) );
				tt += ( ( ajR * t1R ) - ( ajI * t1I ) ) + ( ( bjR * t2R ) - ( bjI * t2I ) );
			}
			ia += sa2;
			ib += sb2;
		}
		vC[ ic ] = tt;
		chk += tt * 0.0;
	}
	if ( chk !== 0.0 || alphaR - alphaR !== 0.0 || alphaI - alphaI !== 0.0 ) {
		// NaN: the reference's column loop, which skips a zero pair A(j,l), B(j,l) exactly as the reference does...
		for ( j = 0; j < N; j++ ) {
			if ( upper ) {
				column( j, 0, j, 0, K, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
			} else {
				column( j, j + 1, N, 0, K, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
			}
		}
		return;
	}

	nb = N - ( N % 2 );
	for ( j = 0; j < nb; j += 2 ) {
		for ( l0 = 0; l0 < K; l0 += KB ) {
			l1 = ( l0 + KB < K ) ? l0 + KB : K;
			if ( fill( j, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB ) ) {
				if ( upper ) {
					column( j, 0, j, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
					column( j + 1, 0, j + 1, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
				} else {
					column( j, j + 1, N, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
					column( j + 1, j + 2, N, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
				}
				continue;
			}
			if ( upper ) {
				for ( i = 0; i + 2 <= j; i += 2 ) {
					tile( oC + ( i * sc1 ) + ( j * sc2 ), oA + ( i * sa1 ) + ( l0 * sa2 ), oB + ( i * sb1 ) + ( l0 * sb2 ), l1 - l0, vA, sa1, sa2, vB, sb1, sb2, vC, sc1, sc2 );
				}

				// C(j,j+1):
				column( j + 1, j, j + 1, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
			} else {
				// C(j+1,j):
				column( j, j + 1, j + 2, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
				for ( i = j + 2; i + 2 <= N; i += 2 ) {
					tile( oC + ( i * sc1 ) + ( j * sc2 ), oA + ( i * sa1 ) + ( l0 * sa2 ), oB + ( i * sb1 ) + ( l0 * sb2 ), l1 - l0, vA, sa1, sa2, vB, sb1, sb2, vC, sc1, sc2 );
				}

				// Odd remainder row N-1:
				if ( i < N ) {
					column( j, i, N, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
					column( j + 1, i, N, l0, l1, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
				}
			}
		}
	}

	// Odd last column (upper; in the lower triangle it has no off-diagonal entries):
	if ( upper && nb < N ) {
		column( nb, 0, nb, 0, K, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, vC, sc1, sc2, oC );
	}
}

/**
* Stores one entry of the conjugate-transpose update in the reference's order: `C(i,j) = ( beta*C(i,j) + alpha*TEMP1 ) + conj(alpha)*TEMP2` (`beta = 0`: `alpha*TEMP1 + conj(alpha)*TEMP2`); on the diagonal, the real part `beta*DBLE(C(j,j)) + DBLE( alpha*TEMP1 + conj(alpha)*TEMP2 )` and a zero imaginary part.
*
* @private
* @param {Float64Array} vC - `C` as doubles
* @param {integer} q - index of the entry in `vC`
* @param {boolean} diag - whether the entry is on the diagonal
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {number} beta - real scalar multiplier for `C`
* @param {number} s1R - real part of TEMP1
* @param {number} s1I - imaginary part of TEMP1
* @param {number} s2R - real part of TEMP2
* @param {number} s2I - imaginary part of TEMP2
*/
function store( vC, q, diag, alphaR, alphaI, beta, s1R, s1I, s2R, s2I ) {
	let q1R, q1I, q2R, q2I, x, y;
	q1R = ( alphaR * s1R ) - ( alphaI * s1I );
	q2R = ( alphaR * s2R ) - ( -alphaI * s2I );
	if ( diag ) {
		vC[ q ] = ( beta === 0.0 ) ? q1R + q2R : ( beta * vC[ q ] ) + ( q1R + q2R );
		vC[ q + 1 ] = 0.0;
		return;
	}
	q1I = ( alphaR * s1I ) + ( alphaI * s1R );
	q2I = ( alphaR * s2I ) + ( -alphaI * s2R );
	if ( beta === 0.0 ) {
		vC[ q ] = q1R + q2R;
		vC[ q + 1 ] = q1I + q2I;
	} else {
		x = vC[ q ];
		y = vC[ q + 1 ];
		vC[ q ] = ( mixed.rmulRe( beta, x, y ) + q1R ) + q2R;
		vC[ q + 1 ] = ( mixed.rmulIm( beta, x, y ) + q1I ) + q2I;
	}
}

/**
* Computes the conjugate-transpose update `C := alpha*A^H*B + conj(alpha)*B^H*A + beta*C` over one triangle (`alpha` nonzero, `K >= 1`) in the reference's per-entry order, with 2x2 complex register tiles.
*
* Each entry keeps the reference's two sums, `TEMP1 = sum conj(A(l,i))*B(l,j)` and `TEMP2 = sum conj(B(l,i))*A(l,j)` (from zero, `l` in order), and applies `alpha`, `conj(alpha)` and `beta` at the end (`store`). A tile holds both sums of its four entries in registers (16 doubles).
*
* @private
* @param {boolean} upper - whether the upper triangle of `C` is referenced
* @param {NonNegativeInteger} N - order of `C`
* @param {PositiveInteger} K - number of rows of `A` and `B`
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {Float64Array} vA - `A` as doubles
* @param {integer} sa1 - first-dimension stride of `A` (in doubles)
* @param {integer} sa2 - second-dimension stride of `A` (in doubles)
* @param {NonNegativeInteger} oA - offset of `A` (in doubles)
* @param {Float64Array} vB - `B` as doubles
* @param {integer} sb1 - first-dimension stride of `B` (in doubles)
* @param {integer} sb2 - second-dimension stride of `B` (in doubles)
* @param {NonNegativeInteger} oB - offset of `B` (in doubles)
* @param {number} beta - real scalar multiplier for `C`
* @param {Float64Array} vC - `C` as doubles
* @param {integer} sc1 - first-dimension stride of `C` (in doubles)
* @param {integer} sc2 - second-dimension stride of `C` (in doubles)
* @param {NonNegativeInteger} oC - offset of `C` (in doubles)
*/
function ctrans( upper, N, K, alphaR, alphaI, vA, sa1, sa2, oA, vB, sb1, sb2, oB, beta, vC, sc1, sc2, oC ) {
	let s00R, s00I, s10R, s10I, s01R, s01I, s11R, s11I, t00R, t00I, t10R, t10I, t01R, t01I, t11R, t11I;
	let a0R, a0I, a1R, a1I, b0R, b0I, b1R, b1I, uR, uI, vR, vI;
	let pa0, pa1, pb0, pb1, qa0, qa1, qb0, qb1, pak, pbk, pc, nb, i, j, l, ii;

	// op(A)(i,l) = A(l,i): the row of op(A) runs along the second dimension of A.
	nb = N - ( N % 2 );
	for ( j = 0; j < nb; j += 2 ) {
		qa0 = oA + ( j * sa2 );
		qa1 = qa0 + sa2;
		qb0 = oB + ( j * sb2 );
		qb1 = qb0 + sb2;
		if ( upper ) {
			i = 0;
		} else {
			cell( j, j );
			cell( j + 1, j );
			cell( j + 1, j + 1 );
			i = j + 2;
		}
		for ( ; ( upper ) ? i + 2 <= j : i + 2 <= N; i += 2 ) {
			s00R = 0.0; s00I = 0.0; s10R = 0.0; s10I = 0.0; s01R = 0.0; s01I = 0.0; s11R = 0.0; s11I = 0.0;
			t00R = 0.0; t00I = 0.0; t10R = 0.0; t10I = 0.0; t01R = 0.0; t01I = 0.0; t11R = 0.0; t11I = 0.0;
			pa0 = oA + ( i * sa2 );
			pa1 = pa0 + sa2;
			pb0 = oB + ( i * sb2 );
			pb1 = pb0 + sb2;
			for ( l = 0; l < K; l++ ) {
				pak = l * sa1;
				pbk = l * sb1;
				a0R = vA[ pa0 + pak ]; a0I = -vA[ pa0 + pak + 1 ]; a1R = vA[ pa1 + pak ]; a1I = -vA[ pa1 + pak + 1 ];
				b0R = vB[ pb0 + pbk ]; b0I = -vB[ pb0 + pbk + 1 ]; b1R = vB[ pb1 + pbk ]; b1I = -vB[ pb1 + pbk + 1 ];
				uR = vB[ qb0 + pbk ]; uI = vB[ qb0 + pbk + 1 ]; vR = vA[ qa0 + pak ]; vI = vA[ qa0 + pak + 1 ];
				s00R += ( a0R * uR ) - ( a0I * uI ); s00I += ( a0R * uI ) + ( a0I * uR ); t00R += ( b0R * vR ) - ( b0I * vI ); t00I += ( b0R * vI ) + ( b0I * vR );
				s10R += ( a1R * uR ) - ( a1I * uI ); s10I += ( a1R * uI ) + ( a1I * uR ); t10R += ( b1R * vR ) - ( b1I * vI ); t10I += ( b1R * vI ) + ( b1I * vR );
				uR = vB[ qb1 + pbk ]; uI = vB[ qb1 + pbk + 1 ]; vR = vA[ qa1 + pak ]; vI = vA[ qa1 + pak + 1 ];
				s01R += ( a0R * uR ) - ( a0I * uI ); s01I += ( a0R * uI ) + ( a0I * uR ); t01R += ( b0R * vR ) - ( b0I * vI ); t01I += ( b0R * vI ) + ( b0I * vR );
				s11R += ( a1R * uR ) - ( a1I * uI ); s11I += ( a1R * uI ) + ( a1I * uR ); t11R += ( b1R * vR ) - ( b1I * vI ); t11I += ( b1R * vI ) + ( b1I * vR );
			}
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			store( vC, pc, false, alphaR, alphaI, beta, s00R, s00I, t00R, t00I );
			store( vC, pc + sc1, false, alphaR, alphaI, beta, s10R, s10I, t10R, t10I );
			store( vC, pc + sc2, false, alphaR, alphaI, beta, s01R, s01I, t01R, t01I );
			store( vC, pc + sc1 + sc2, false, alphaR, alphaI, beta, s11R, s11I, t11R, t11I );
		}
		if ( upper ) {
			for ( ii = i; ii < j + 1; ii++ ) {
				cell( ii, j );
			}
			for ( ii = i; ii < j + 2; ii++ ) {
				cell( ii, j + 1 );
			}
		} else {
			for ( ii = i; ii < N; ii++ ) {
				cell( ii, j );
				cell( ii, j + 1 );
			}
		}
	}
	for ( j = nb; j < N; j++ ) {
		for ( ii = ( upper ) ? 0 : j; ii < ( ( upper ) ? j + 1 : N ); ii++ ) {
			cell( ii, j );
		}
	}

	/**
	* Computes and stores one entry `C(ii,jj)`.
	*
	* @private
	* @param {number} ii - row index of `C` (0-based)
	* @param {number} jj - column index of `C` (0-based)
	*/
	function cell( ii, jj ) {
		let s1R, s1I, s2R, s2I, xR, xI, yR, yI, zR, zI, wR, wI, pAi, pBi, pAj, pBj, m;
		s1R = 0.0;
		s1I = 0.0;
		s2R = 0.0;
		s2I = 0.0;
		pAi = oA + ( ii * sa2 );
		pBi = oB + ( ii * sb2 );
		pAj = oA + ( jj * sa2 );
		pBj = oB + ( jj * sb2 );
		for ( m = 0; m < K; m++ ) {
			xR = vA[ pAi ];
			xI = -vA[ pAi + 1 ];
			yR = vB[ pBj ];
			yI = vB[ pBj + 1 ];
			zR = vB[ pBi ];
			zI = -vB[ pBi + 1 ];
			wR = vA[ pAj ];
			wI = vA[ pAj + 1 ];
			s1R += ( xR * yR ) - ( xI * yI );
			s1I += ( xR * yI ) + ( xI * yR );
			s2R += ( zR * wR ) - ( zI * wI );
			s2I += ( zR * wI ) + ( zI * wR );
			pAi += sa1;
			pBi += sb1;
			pAj += sa1;
			pBj += sb1;
		}
		store( vC, oC + ( ii * sc1 ) + ( jj * sc2 ), ii === jj, alphaR, alphaI, beta, s1R, s1I, s2R, s2I );
	}
}


// MAIN //

/**
* Performs one of the Hermitian rank 2k operations C := α·A·Bᴴ + conj(α)·B·Aᴴ + β·C, or C := α·Aᴴ·B + conj(α)·Bᴴ·A + β·C.
*
* ## Notes
*
* -   Both modes use 2x2 complex register tiles over the stored triangle and give the reference's result bit for bit: each entry of `C` sees the reference's operations in the reference's order (`notrans`, `ctrans`).
* -   The complex product is the 4-mul/2-add form. The diagonal of `C` is real: its imaginary part is stored as zero, and any stored imaginary part is ignored (reference DBLE). The opposite triangle is never touched.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {('no-transpose'|'conjugate-transpose')} trans - `'no-transpose'` or `'conjugate-transpose'`
* @param {NonNegativeInteger} N - order of matrix C
* @param {NonNegativeInteger} K - number of columns of A,B (if trans = 'no-transpose') or rows (if trans = 'conjugate-transpose')
* @param {Complex128} alpha - complex scalar multiplier
* @param {Complex128Array} A - complex input matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (in complex elements)
* @param {Complex128Array} B - complex input matrix
* @param {integer} strideB1 - stride of the first dimension of B (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (in complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (in complex elements)
* @param {number} beta - REAL scalar multiplier for C
* @param {Complex128Array} C - input/output Hermitian matrix (only upper or lower triangle accessed)
* @param {integer} strideC1 - stride of the first dimension of C (in complex elements)
* @param {integer} strideC2 - stride of the second dimension of C (in complex elements)
* @param {NonNegativeInteger} offsetC - index offset for C (in complex elements)
* @returns {Complex128Array} `C`
*/
function zher2k( uplo, trans, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let temp1R, temp1I, temp2R, temp2I;
	let ic, i, j, l, tR, tI;

	const upper = ( uplo === 'upper' );
	const nota = ( trans === 'no-transpose' );

	const alphaR = real( alpha );
	const alphaI = imag( alpha );

	if ( N === 0 || ( ( ( alphaR === 0.0 && alphaI === 0.0 ) || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;
	const Bv = reinterpret( B, 0 );
	const oB = offsetB * 2;
	const Cv = reinterpret( C, 0 );
	const oC = offsetC * 2;

	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;

	if ( K === 0 && !nota && ( alphaR !== 0.0 || alphaI !== 0.0 ) ) {
		// The reference's dot-form branch still forms alpha*TEMP1 + conj(alpha)*TEMP2 with TEMP1 = TEMP2 = 0 (after beta*C; DBLE of it on the diagonal): a non-finite alpha gives NaN, and the sign of a zero can change...
		temp1R = ( alphaR * 0.0 ) - ( alphaI * 0.0 ); // alpha*TEMP1
		temp1I = ( alphaR * 0.0 ) + ( alphaI * 0.0 );
		temp2R = ( alphaR * 0.0 ) - ( -alphaI * 0.0 ); // conj(alpha)*TEMP2
		temp2I = ( alphaR * 0.0 ) + ( -alphaI * 0.0 );
		for ( j = 0; j < N; j++ ) {
			i = ( upper ) ? 0 : j;
			l = ( upper ) ? j + 1 : N;
			ic = oC + ( i * sc1 ) + ( j * sc2 );
			for ( ; i < l; i++ ) {
				if ( i === j ) {
					Cv[ ic ] = ( beta === 0.0 ) ? temp1R + temp2R : ( beta * Cv[ ic ] ) + ( temp1R + temp2R );
					Cv[ ic + 1 ] = 0.0;
				} else if ( beta === 0.0 ) {
					Cv[ ic ] = temp1R + temp2R;
					Cv[ ic + 1 ] = temp1I + temp2I;
				} else {
					tR = Cv[ ic ];
					tI = Cv[ ic + 1 ];
					Cv[ ic ] = ( mixed.rmulRe( beta, tR, tI ) + temp1R ) + temp2R;
					Cv[ ic + 1 ] = ( mixed.rmulIm( beta, tR, tI ) + temp1I ) + temp2I;
				}
				ic += sc1;
			}
		}
		return C;
	}

	// No multiply (alpha==0 or K==0, and beta!=1): scale the stored triangle by
	// beta, forcing the diagonal real (imag=0). Reference DBLE semantics.
	if ( ( alphaR === 0.0 && alphaI === 0.0 ) || K === 0 ) {
		if ( upper ) {
			for ( j = 0; j < N; j++ ) {
				ic = oC + ( j * sc2 );
				if ( beta === 0.0 ) {
					for ( i = 0; i <= j; i++ ) {
						Cv[ ic ] = 0.0;
						Cv[ ic + 1 ] = 0.0;
						ic += sc1;
					}
				} else {
					for ( i = 0; i < j; i++ ) {
						tR = Cv[ ic ];
						tI = Cv[ ic + 1 ];
						Cv[ ic ] = mixed.rmulRe( beta, tR, tI );
						Cv[ ic + 1 ] = mixed.rmulIm( beta, tR, tI );
						ic += sc1;
					}
					Cv[ ic ] *= beta;
					Cv[ ic + 1 ] = 0.0;
				}
			}
		} else if ( beta === 0.0 ) {
			for ( j = 0; j < N; j++ ) {
				ic = oC + ( j * sc1 ) + ( j * sc2 );
				for ( i = j; i < N; i++ ) {
					Cv[ ic ] = 0.0;
					Cv[ ic + 1 ] = 0.0;
					ic += sc1;
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				ic = oC + ( j * sc1 ) + ( j * sc2 );
				Cv[ ic ] *= beta;
				Cv[ ic + 1 ] = 0.0;
				ic += sc1;
				for ( i = j + 1; i < N; i++ ) {
					tR = Cv[ ic ];
					tI = Cv[ ic + 1 ];
					Cv[ ic ] = mixed.rmulRe( beta, tR, tI );
					Cv[ ic + 1 ] = mixed.rmulIm( beta, tR, tI );
					ic += sc1;
				}
			}
		}
		return C;
	}

	if ( nota && N < SMALL ) {
		small( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC );
	} else if ( nota ) {
		notrans( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC );
	} else {
		ctrans( upper, N, K, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, sb2, oB, beta, Cv, sc1, sc2, oC );
	}
	return C;
}


// EXPORTS //

export default zher2k;
