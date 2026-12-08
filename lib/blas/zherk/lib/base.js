/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines-per-function, max-params, max-statements, max-depth */

// MODULES //

import { reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';


// VARIABLES //

// K-strip length for no-transpose; W holds TEMP = alpha*conj(A(j,l)) for two columns over one strip (fixed size, not workspace):
const KS = 256;
const W = new Float64Array( 4 * KS );


// FUNCTIONS //

/**
* Computes columns `c0` to `c1-1` of `C(triangle) := alpha*A*A^H + beta*C` (no-transpose) as the reference does, with its skip of a zero `A(j,l)`.
*
* ## Notes
*
* -   The reference forms `TEMP = ALPHA*DCONJG(A(J,L))` and updates column `J` of `C` only when `A(J,L)` is nonzero, so
*     an infinity or NaN in `A(I,L)` (or in `alpha`) does not reach `C(I,J)` through a zero `A(J,L)`. `zherk` runs this
*     path for a non-finite `alpha`, and for the columns not yet computed once it meets a row of `A` that is not finite.
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} c0 - first column
* @param {NonNegativeInteger} c1 - one past the last column
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {integer} sa1 - stride of the first dimension of `A` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {NonNegativeInteger} oA - index offset for `A` (in doubles)
* @param {number} beta - real scalar multiplier
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {integer} sc1 - stride of the first dimension of `C` (in doubles)
* @param {integer} sc2 - stride of the second dimension of `C` (in doubles)
* @param {NonNegativeInteger} oC - index offset for `C` (in doubles)
*/
function reference( upper, c0, c1, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) {
	let ajR;
	let ajI;
	let tR;
	let tI;
	let aR;
	let aI;
	let i0;
	let i1;
	let pc;
	let pa;
	let i;
	let j;
	let l;

	for ( j = c0; j < c1; j++ ) {
		i0 = ( upper ) ? 0 : j;
		i1 = ( upper ) ? j + 1 : N;

		// Beta pass over column j of the triangle (DBLE on the diagonal)...
		pc = oC + ( i0 * sc1 ) + ( j * sc2 );
		for ( i = i0; i < i1; i++ ) {
			if ( i === j ) {
				vC[ pc ] = scaled( beta, vC[ pc ] );
				vC[ pc + 1 ] = 0.0;
			} else if ( beta !== 1.0 ) {
				scale( beta, vC, pc );
			}
			pc += sc1;
		}

		// Rank-1 updates, skipping a zero A(j,l)...
		for ( l = 0; l < K; l++ ) {
			pa = oA + ( j * sa1 ) + ( l * sa2 );
			ajR = vA[ pa ];
			ajI = -vA[ pa + 1 ];
			if ( ajR !== 0.0 || ajI !== 0.0 ) {
				tR = mixed.rmulRe( alpha, ajR, ajI );
				tI = mixed.rmulIm( alpha, ajR, ajI );
				pc = oC + ( i0 * sc1 ) + ( j * sc2 );
				pa = oA + ( i0 * sa1 ) + ( l * sa2 );
				for ( i = i0; i < i1; i++ ) {
					aR = vA[ pa ];
					aI = vA[ pa + 1 ];
					vC[ pc ] += ( tR * aR ) - ( tI * aI );
					if ( i !== j ) {
						vC[ pc + 1 ] += ( tR * aI ) + ( tI * aR );
					}
					pc += sc1;
					pa += sa1;
				}
			}
		}
	}
}

/**
* Returns `beta*DBLE(C(j,j))` as the reference's beta pass leaves it (`beta = 0` gives zero, `beta = 1` the value itself).
*
* @private
* @param {number} beta - real scalar multiplier
* @param {number} c - real part of `C(j,j)`
* @returns {number} scaled value
*/
function scaled( beta, c ) {
	if ( beta === 0.0 ) {
		return 0.0;
	}
	if ( beta === 1.0 ) {
		return c;
	}
	return beta * c;
}

/**
* Scales the off-diagonal cell `C(i,j)` by `beta` as the reference does (`beta = 0` stores zero).
*
* @private
* @param {number} beta - real scalar multiplier (not one)
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {NonNegativeInteger} pc - index of `C(i,j)` (in doubles)
*/
function scale( beta, vC, pc ) {
	const x = vC[ pc ];
	const y = vC[ pc + 1 ];
	if ( beta === 0.0 ) {
		vC[ pc ] = 0.0;
		vC[ pc + 1 ] = 0.0;
	} else {
		vC[ pc ] = mixed.rmulRe( beta, x, y );
		vC[ pc + 1 ] = mixed.rmulIm( beta, x, y );
	}
}

/**
* Returns the diagonal entry `C(j,j)` of the no-transpose update in the reference order, skipping a zero `A(j,l)`: `beta*DBLE(C(j,j))` plus `DBLE(TEMP*A(j,l))`, `TEMP = alpha*conj(A(j,l))`, for `l` in order.
*
* @private
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {NonNegativeInteger} pj - index of `A(j,0)` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {number} beta - real scalar multiplier
* @param {number} c - real part of `C(j,j)` on entry
* @returns {number} real part of `C(j,j)` on exit
*/
function diagonal( K, alpha, vA, pj, sa2, beta, c ) {
	let tR;
	let tI;
	let x;
	let y;
	let p;
	let d;
	let l;

	d = scaled( beta, c );
	for ( l = 0; l < K; l++ ) {
		p = pj + ( l * sa2 );
		x = vA[ p ];
		y = -vA[ p + 1 ];
		if ( x !== 0.0 || y !== 0.0 ) {
			tR = mixed.rmulRe( alpha, x, y );
			tI = mixed.rmulIm( alpha, x, y );
			d += ( tR * x ) - ( tI * vA[ p + 1 ] );
		}
	}
	return d;
}

/**
* Updates the off-diagonal cell `C(ii,jj)` over one strip of `l` in the reference order, skipping a zero `A(jj,l)`: scales it by `bt` (`beta` on the first strip, else one), then adds `TEMP*A(ii,l)`, `TEMP = alpha*conj(A(jj,l))`, for `l` in `[l0, l1)`.
*
* @private
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {NonNegativeInteger} pi - index of `A(ii,0)` (in doubles)
* @param {NonNegativeInteger} pj - index of `A(jj,0)` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {number} bt - real scalar multiplier applied first
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {NonNegativeInteger} pc - index of `C(ii,jj)` (in doubles)
* @param {NonNegativeInteger} l0 - first `l`
* @param {NonNegativeInteger} l1 - one past the last `l`
*/
function cell( alpha, vA, pi, pj, sa2, bt, vC, pc, l0, l1 ) {
	let cR;
	let cI;
	let xR;
	let xI;
	let tR;
	let tI;
	let u;
	let v;
	let l;

	if ( bt !== 1.0 ) {
		scale( bt, vC, pc );
	}
	cR = vC[ pc ];
	cI = vC[ pc + 1 ];
	for ( l = l0; l < l1; l++ ) {
		u = pj + ( l * sa2 );
		xR = vA[ u ];
		xI = -vA[ u + 1 ];
		if ( xR !== 0.0 || xI !== 0.0 ) {
			tR = mixed.rmulRe( alpha, xR, xI );
			tI = mixed.rmulIm( alpha, xR, xI );
			v = pi + ( l * sa2 );
			cR += ( tR * vA[ v ] ) - ( tI * vA[ v + 1 ] );
			cI += ( tR * vA[ v + 1 ] ) + ( tI * vA[ v ] );
		}
	}
	vC[ pc ] = cR;
	vC[ pc + 1 ] = cI;
}

/**
* Updates the off-diagonal cell `C(ii,jj)` over one strip of `l` from the precomputed `TEMP` in `W`, as `cell` does; a zero result is recomputed by `cell`.
*
* @private
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {NonNegativeInteger} pi - index of `A(ii,0)` (in doubles)
* @param {NonNegativeInteger} pj - index of `A(jj,0)` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {NonNegativeInteger} w - offset of column `jj` in `W` (0 or 2)
* @param {number} bt - real scalar multiplier applied first
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {NonNegativeInteger} pc - index of `C(ii,jj)` (in doubles)
* @param {NonNegativeInteger} l0 - first `l`
* @param {NonNegativeInteger} l1 - one past the last `l`
*/
function cellW( alpha, vA, pi, pj, sa2, w, bt, vC, pc, l0, l1 ) {
	let cR;
	let cI;
	let tR;
	let tI;
	let aR;
	let aI;
	let x;
	let y;
	let v;
	let l;

	x = vC[ pc ];
	y = vC[ pc + 1 ];
	if ( bt === 1.0 ) {
		cR = x;
		cI = y;
	} else if ( bt === 0.0 ) {
		cR = 0.0;
		cI = 0.0;
	} else {
		cR = mixed.rmulRe( bt, x, y );
		cI = mixed.rmulIm( bt, x, y );
	}
	for ( l = l0; l < l1; l++ ) {
		v = pi + ( l * sa2 );
		aR = vA[ v ];
		aI = vA[ v + 1 ];
		tR = W[ ( 4 * ( l - l0 ) ) + w ];
		tI = W[ ( 4 * ( l - l0 ) ) + w + 1 ];
		cR += ( tR * aR ) - ( tI * aI );
		cI += ( tR * aI ) + ( tI * aR );
	}
	if ( cR === 0.0 || cI === 0.0 ) {
		// A term the reference skips adds a zero: it decides at most the sign of a zero. C still holds its value from before this strip...
		cell( alpha, vA, pi, pj, sa2, bt, vC, pc, l0, l1 );
		return;
	}
	vC[ pc ] = cR;
	vC[ pc + 1 ] = cI;
}

/**
* Stores `TEMP = alpha*conj(A(j,l))` for one column and one strip of `l` in `W`.
*
* @private
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {NonNegativeInteger} pj - index of `A(j,0)` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {NonNegativeInteger} w - offset of the column in `W` (0 or 2)
* @param {NonNegativeInteger} l0 - first `l`
* @param {NonNegativeInteger} l1 - one past the last `l`
*/
function fill( alpha, vA, pj, sa2, w, l0, l1 ) {
	let x;
	let y;
	let p;
	let l;

	for ( l = l0; l < l1; l++ ) {
		p = pj + ( l * sa2 );
		x = vA[ p ];
		y = -vA[ p + 1 ];
		p = ( 4 * ( l - l0 ) ) + w;
		W[ p ] = mixed.rmulRe( alpha, x, y );
		W[ p + 1 ] = mixed.rmulIm( alpha, x, y );
	}
}

/**
* Computes columns `j` and `j+1` of the no-transpose update in the reference order, unless row `j` or `j+1` of `A` is not finite.
*
* ## Notes
*
* -   First the diagonal block (`C(j,j)`, `C(j+1,j+1)` and the cell between them), from `TEMP = alpha*conj(A(j,l))` and
*     `alpha*conj(A(j+1,l))`, which this loop also stores in `W` for one strip of `KS` values of `l`. A diagonal that is not finite flags an
*     infinity or NaN in row `j` or `j+1` of `A` (or a non-finite `C(j,j)`, or an overflow): nothing is stored and the
*     caller hands these columns to `reference`. The other rows of `A` that these columns use have been checked by the
*     column pairs before (upper: the columns are taken left to right; lower: right to left).
* -   Then the 2x2 complex register tiles strictly off the diagonal block, whose accumulators start from `beta*C` and
*     add `TEMP*A(i,l)` for `l` in order.
* -   A zero `A(j,l)` is skipped by the reference. With finite data that term adds a zero, which can change only the
*     sign of a zero result, so a zero result is recomputed by the scalar loop with the skips.
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} j - first column of the pair
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {integer} sa1 - stride of the first dimension of `A` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {NonNegativeInteger} oA - index offset for `A` (in doubles)
* @param {number} beta - real scalar multiplier
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {integer} sc1 - stride of the first dimension of `C` (in doubles)
* @param {integer} sc2 - stride of the second dimension of `C` (in doubles)
* @param {NonNegativeInteger} oC - index offset for `C` (in doubles)
* @returns {boolean} boolean indicating whether the columns were computed
*/
function pair( upper, j, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) {
	// 8 complex-tile accumulator doubles declared first (V8 register allocation is sensitive to declaration order).
	let c00R, c00I, c10R, c10I, c01R, c01I, c11R, c11I, a0R, a0I, a1R, a1I, t0R;
	let t0I, t1R, t1I, x, pa0, pa1, pak, pc, pw, i, l, kb, ke, bt, d0, d1, xR, xI;

	const pb0 = oA + ( j * sa1 );
	const pb1 = pb0 + sa1;
	const pd0 = oC + ( j * sc1 ) + ( j * sc2 );
	const pd1 = pd0 + sc1 + sc2;
	const px = ( upper ) ? pd0 + sc2 : pd0 + sc1;

	// The diagonal block...
	d0 = scaled( beta, vC[ pd0 ] );
	d1 = scaled( beta, vC[ pd1 ] );
	xR = vC[ px ];
	xI = vC[ px + 1 ];
	if ( beta === 0.0 ) {
		xR = 0.0;
		xI = 0.0;
	} else if ( beta !== 1.0 ) {
		x = xR;
		xR = mixed.rmulRe( beta, x, xI );
		xI = mixed.rmulIm( beta, x, xI );
	}
	for ( kb = 0; kb < K; kb += KS ) {
		ke = ( kb + KS < K ) ? kb + KS : K;
		for ( l = kb; l < ke; l++ ) {
			pak = l * sa2;
			a0R = vA[ pb0 + pak ]; a0I = vA[ pb0 + pak + 1 ]; a1R = vA[ pb1 + pak ]; a1I = vA[ pb1 + pak + 1 ];
			t0R = mixed.rmulRe( alpha, a0R, -a0I ); t0I = mixed.rmulIm( alpha, a0R, -a0I );
			t1R = mixed.rmulRe( alpha, a1R, -a1I ); t1I = mixed.rmulIm( alpha, a1R, -a1I );
			pw = 4 * ( l - kb );
			W[ pw ] = t0R; W[ pw + 1 ] = t0I; W[ pw + 2 ] = t1R; W[ pw + 3 ] = t1I;
			d0 += ( t0R * a0R ) - ( t0I * a0I );
			d1 += ( t1R * a1R ) - ( t1I * a1I );
			if ( upper ) {
				xR += ( t1R * a0R ) - ( t1I * a0I ); xI += ( t1R * a0I ) + ( t1I * a0R );
			} else {
				xR += ( t0R * a1R ) - ( t0I * a1I ); xI += ( t0R * a1I ) + ( t0I * a1R );
			}
		}
	}
	if ( d0 - d0 !== 0.0 || d1 - d1 !== 0.0 ) {
		return false;
	}
	if ( d0 === 0.0 ) {
		d0 = diagonal( K, alpha, vA, pb0, sa2, beta, vC[ pd0 ] );
	}
	if ( d1 === 0.0 ) {
		d1 = diagonal( K, alpha, vA, pb1, sa2, beta, vC[ pd1 ] );
	}
	vC[ pd0 ] = d0;
	vC[ pd0 + 1 ] = 0.0;
	vC[ pd1 ] = d1;
	vC[ pd1 + 1 ] = 0.0;
	if ( xR === 0.0 || xI === 0.0 ) {
		// A term the reference skips adds a zero: it decides at most the sign of a zero...
		if ( upper ) {
			cell( alpha, vA, pb0, pb1, sa2, beta, vC, px, 0, K );
		} else {
			cell( alpha, vA, pb1, pb0, sa2, beta, vC, px, 0, K );
		}
	} else {
		vC[ px ] = xR;
		vC[ px + 1 ] = xI;
	}

	// The tiles strictly off the diagonal block: rows i, i+1 with i+1 < j (upper) or i >= j+2 (lower)...
	const i0 = ( upper ) ? 0 : j + 2;
	const i1 = ( upper ) ? j : N;
	for ( kb = 0; kb < K; kb += KS ) {
		ke = ( kb + KS < K ) ? kb + KS : K;
		bt = ( kb === 0 ) ? beta : 1.0;
		if ( K > KS ) {
			fill( alpha, vA, pb0, sa2, 0, kb, ke );
			fill( alpha, vA, pb1, sa2, 2, kb, ke );
		}
		for ( i = i0; i + 2 <= i1; i += 2 ) {
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			c00R = vC[ pc ]; c00I = vC[ pc + 1 ]; c10R = vC[ pc + sc1 ]; c10I = vC[ pc + sc1 + 1 ];
			c01R = vC[ pc + sc2 ]; c01I = vC[ pc + sc2 + 1 ]; c11R = vC[ pc + sc1 + sc2 ]; c11I = vC[ pc + sc1 + sc2 + 1 ];
			if ( bt === 0.0 ) {
				c00R = 0.0; c00I = 0.0; c10R = 0.0; c10I = 0.0; c01R = 0.0; c01I = 0.0; c11R = 0.0; c11I = 0.0;
			} else if ( bt !== 1.0 ) {
				x = c00R; c00R = mixed.rmulRe( bt, x, c00I ); c00I = mixed.rmulIm( bt, x, c00I );
				x = c10R; c10R = mixed.rmulRe( bt, x, c10I ); c10I = mixed.rmulIm( bt, x, c10I );
				x = c01R; c01R = mixed.rmulRe( bt, x, c01I ); c01I = mixed.rmulIm( bt, x, c01I );
				x = c11R; c11R = mixed.rmulRe( bt, x, c11I ); c11I = mixed.rmulIm( bt, x, c11I );
			}
			pa0 = oA + ( i * sa1 );
			pa1 = pa0 + sa1;
			for ( l = kb; l < ke; l++ ) {
				pak = l * sa2;
				a0R = vA[ pa0 + pak ]; a0I = vA[ pa0 + pak + 1 ]; a1R = vA[ pa1 + pak ]; a1I = vA[ pa1 + pak + 1 ];
				pw = 4 * ( l - kb );
				t0R = W[ pw ]; t0I = W[ pw + 1 ]; t1R = W[ pw + 2 ]; t1I = W[ pw + 3 ];
				c00R += ( t0R * a0R ) - ( t0I * a0I ); c00I += ( t0R * a0I ) + ( t0I * a0R );
				c10R += ( t0R * a1R ) - ( t0I * a1I ); c10I += ( t0R * a1I ) + ( t0I * a1R );
				c01R += ( t1R * a0R ) - ( t1I * a0I ); c01I += ( t1R * a0I ) + ( t1I * a0R );
				c11R += ( t1R * a1R ) - ( t1I * a1I ); c11I += ( t1R * a1I ) + ( t1I * a1R );
			}
			if ( c00R === 0.0 || c00I === 0.0 || c10R === 0.0 || c10I === 0.0 || c01R === 0.0 || c01I === 0.0 || c11R === 0.0 || c11I === 0.0 ) {
				// A term the reference skips adds a zero: it decides at most the sign of a zero. C still holds its value from before this strip...
				cell( alpha, vA, pa0, pb0, sa2, bt, vC, pc, kb, ke );
				cell( alpha, vA, pa1, pb0, sa2, bt, vC, pc + sc1, kb, ke );
				cell( alpha, vA, pa0, pb1, sa2, bt, vC, pc + sc2, kb, ke );
				cell( alpha, vA, pa1, pb1, sa2, bt, vC, pc + sc1 + sc2, kb, ke );
			} else {
				vC[ pc ] = c00R; vC[ pc + 1 ] = c00I; vC[ pc + sc1 ] = c10R; vC[ pc + sc1 + 1 ] = c10I;
				vC[ pc + sc2 ] = c01R; vC[ pc + sc2 + 1 ] = c01I; vC[ pc + sc1 + sc2 ] = c11R; vC[ pc + sc1 + sc2 + 1 ] = c11I;
			}
		}

		// Lower with N odd: the last row, past the tiles...
		if ( i < i1 ) {
			pa0 = oA + ( i * sa1 );
			pc = oC + ( i * sc1 ) + ( j * sc2 );
			cellW( alpha, vA, pa0, pb0, sa2, 0, bt, vC, pc, kb, ke );
			cellW( alpha, vA, pa0, pb1, sa2, 2, bt, vC, pc + sc2, kb, ke );
		}
	}
	return true;
}

/**
* Computes the last column `j = N-1` (N odd) of the no-transpose update in the reference order, unless row `j` of `A` is not finite.
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} j - column
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {integer} sa1 - stride of the first dimension of `A` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {NonNegativeInteger} oA - index offset for `A` (in doubles)
* @param {number} beta - real scalar multiplier
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {integer} sc1 - stride of the first dimension of `C` (in doubles)
* @param {integer} sc2 - stride of the second dimension of `C` (in doubles)
* @param {NonNegativeInteger} oC - index offset for `C` (in doubles)
* @returns {boolean} boolean indicating whether the column was computed
*/
function last( upper, j, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) {
	let kb;
	let ke;
	let bt;
	let i;

	const pb = oA + ( j * sa1 );
	const pd = oC + ( j * sc1 ) + ( j * sc2 );
	const d = diagonal( K, alpha, vA, pb, sa2, beta, vC[ pd ] );
	if ( d - d !== 0.0 ) {
		return false;
	}
	vC[ pd ] = d;
	vC[ pd + 1 ] = 0.0;
	if ( upper ) {
		for ( kb = 0; kb < K; kb += KS ) {
			ke = ( kb + KS < K ) ? kb + KS : K;
			bt = ( kb === 0 ) ? beta : 1.0;
			fill( alpha, vA, pb, sa2, 0, kb, ke );
			for ( i = 0; i < j; i++ ) {
				cellW( alpha, vA, oA + ( i * sa1 ), pb, sa2, 0, bt, vC, oC + ( i * sc1 ) + ( j * sc2 ), kb, ke );
			}
		}
	}
	return true;
}

/**
* Computes `C(triangle) := alpha*A*A^H + beta*C` (no-transpose) in the reference order.
*
* ## Notes
*
* -   The reference: `beta*C` first (`DBLE` on the diagonal), then, for `l` in order, `C(i,j) = C(i,j) + TEMP*A(i,l)`
*     with `TEMP = alpha*conj(A(j,l))`, skipping a zero `A(j,l)`; the diagonal is `DBLE(C(j,j)) + DBLE(TEMP*A(j,l))`.
* -   Columns go by pairs (`pair`), left to right (upper) or right to left (lower), so that a pair's diagonal block has
*     checked every row of `A` its cells use. At the first row of `A` that is not finite (or for a non-finite `alpha`),
*     the columns not yet computed take `reference`, whose skips decide the result (ticket 0156).
*
* @private
* @param {boolean} upper - boolean indicating whether the upper triangle of `C` is stored
* @param {NonNegativeInteger} N - order of matrix `C`
* @param {NonNegativeInteger} K - number of columns of `A`
* @param {number} alpha - real scalar multiplier
* @param {Float64Array} vA - `A` as interleaved doubles
* @param {integer} sa1 - stride of the first dimension of `A` (in doubles)
* @param {integer} sa2 - stride of the second dimension of `A` (in doubles)
* @param {NonNegativeInteger} oA - index offset for `A` (in doubles)
* @param {number} beta - real scalar multiplier
* @param {Float64Array} vC - `C` as interleaved doubles
* @param {integer} sc1 - stride of the first dimension of `C` (in doubles)
* @param {integer} sc2 - stride of the second dimension of `C` (in doubles)
* @param {NonNegativeInteger} oC - index offset for `C` (in doubles)
*/
function noTranspose( upper, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) {
	let j;

	const nb = N - ( N % 2 );
	if ( alpha - alpha !== 0.0 ) {
		reference( upper, 0, N, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC );
		return;
	}
	if ( upper ) {
		for ( j = 0; j < nb; j += 2 ) {
			if ( !pair( upper, j, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) ) {
				reference( upper, j, N, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC );
				return;
			}
		}
		if ( nb < N && !last( upper, nb, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) ) {
			reference( upper, nb, N, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC );
		}
		return;
	}
	if ( nb < N && !last( upper, nb, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) ) {
		reference( upper, 0, N, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC );
		return;
	}
	for ( j = nb - 2; j >= 0; j -= 2 ) {
		if ( !pair( upper, j, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC ) ) {
			reference( upper, 0, j + 2, N, K, alpha, vA, sa1, sa2, oA, beta, vC, sc1, sc2, oC );
			return;
		}
	}
}


// MAIN //

/**
* Performs one of the Hermitian rank k operations C := α·A·Aᴴ + β·C, or C := α·Aᴴ·A + β·C.
*
* ## Notes
*
* -   2x2 complex register-tiled kernel over the STORED triangle (the settled
*     complex level-3 tile geometry; see bench/zgemm-opt/GEOMETRY.md), in the
*     reference's order of operations on both branches, so results match the
*     reference bit for bit.
* -   trans=N (`noTranspose`): the reference's axpy order. beta first, then
*     C(i,j) += TEMP*A(i,l), TEMP = alpha*conj(A(j,l)), l in order, with the
*     tile's accumulators loaded from C; see `noTranspose`.
* -   trans=C: the reference's dot form. Each C(i,j) is accumulated in
*     registers across the whole K loop from zero, then C = alpha*TEMP +
*     beta*C. Layout handled by effective strides (ar, ak); the conjugation is
*     a hoisted +/-1 sign flag on the imaginary lane (csa on the row operand,
*     csb on the column operand).
* -   Faithful 4-mul/2-add complex product (no Gauss/Karatsuba).
* -   Full 2x2 tiles lie strictly off the diagonal; the diagonal-straddling
*     fringe and remainders use scalar cells. The diagonal is real: computed
*     first, in its own pass, with imag = 0, ignoring any stored imaginary
*     part (reference DBLE semantics).
* -   The opposite triangle of C is never read or written.
* -   K==0 with trans=C is not a quick return: the reference still stores
*     alpha*0 + beta*C, which the tiled path forms with zero accumulators.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {('no-transpose'|'conjugate-transpose')} trans - `'no-transpose'` for A*A^H, `'conjugate-transpose'` for A^H*A
* @param {NonNegativeInteger} N - order of matrix C
* @param {NonNegativeInteger} K - number of columns of A (if trans = 'no-transpose') or rows (if trans = 'conjugate-transpose')
* @param {number} alpha - real scalar multiplier
* @param {Complex128Array} A - complex input matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (in complex elements)
* @param {number} beta - real scalar multiplier
* @param {Complex128Array} C - input/output Hermitian matrix (only upper or lower triangle accessed)
* @param {integer} strideC1 - stride of the first dimension of C (in complex elements)
* @param {integer} strideC2 - stride of the second dimension of C (in complex elements)
* @param {NonNegativeInteger} offsetC - index offset for C (in complex elements)
* @returns {Complex128Array} `C`
*/
function zherk( uplo, trans, N, K, alpha, A, strideA1, strideA2, offsetA, beta, C, strideC1, strideC2, offsetC ) {
	// 8 complex-tile accumulator doubles declared first (V8 register allocation
	// is sensitive to declaration order; see bench/dgemm-opt/reports/).
	let c00R, c00I, c10R, c10I, c01R, c01I, c11R, c11I, a0R, a0I, a1R, a1I, b0R;
	let b0I, b1R, b1I, pa0, pa1, pb0, pb1, pak, pc, tR, tI;
	/** @type {number} */
	let ar;
	/** @type {number} */
	let ak;
	/** @type {number} */
	let csa;
	/** @type {number} */
	let csb;
	/** @type {number} */
	let sc1;
	/** @type {number} */
	let sc2;
	let i, j, l, ii, ic;
	/** @type {number} */
	let oA;
	/** @type {number} */
	let oC;
	/** @type {Float64Array} */
	let Av;
	/** @type {Float64Array} */
	let Cv;

	const upper = ( uplo === 'upper' );
	const nota = ( trans === 'no-transpose' );

	if ( N === 0 || ( ( alpha === 0.0 || K === 0 ) && beta === 1.0 ) ) {
		return C;
	}

	// Float64Array views; offsets/strides in Float64 units.
	Av = reinterpret( A, 0 );
	oA = offsetA * 2;
	Cv = reinterpret( C, 0 );
	oC = offsetC * 2;

	// Effective strides for trans=C: op(A)(i,l) = A(l,i) = A[ oA + (i*ar) + (l*ak) ]. csa/csb carry the conjugation.
	ar = strideA2 * 2;
	ak = strideA1 * 2;
	csa = -1.0; // conj on row operand
	csb = 1.0;
	sc1 = strideC1 * 2;
	sc2 = strideC2 * 2;

	// No multiply (alpha==0, or K==0 with trans=N; beta!=1): scale the stored
	// triangle by beta, forcing the diagonal real (imag=0). Reference DBLE
	// semantics. With trans=C and K==0 the reference still stores
	// alpha*0 + beta*C (NaN for a non-finite alpha), as the tiled path does.
	if ( alpha === 0.0 || ( K === 0 && nota ) ) {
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
					// Diagonal: scale real part only, imag = 0.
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
				// Diagonal: scale real part only, imag = 0.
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

	// No-transpose: the reference's axpy order, with its skip of a zero A(j,l)...
	if ( nota ) {
		noTranspose( upper, N, K, alpha, Av, strideA1 * 2, strideA2 * 2, oA, beta, Cv, sc1, sc2, oC );
		return C;
	}

	// Conjugate-transpose: the diagonal first (it touches no other cell of C), RTEMP = sum DBLE(conj(A(l,j))*A(l,j)) as in the reference...
	for ( j = 0; j < N; j++ ) {
		pb0 = oA + ( j * ar );
		tR = 0.0;
		for ( l = 0; l < K; l++ ) {
			pak = pb0 + ( l * ak );
			a0R = Av[ pak ];
			a0I = Av[ pak + 1 ];
			tR += ( a0R * a0R ) + ( a0I * a0I );
		}
		pc = oC + ( j * sc1 ) + ( j * sc2 );
		if ( beta === 0.0 ) {
			Cv[ pc ] = alpha * tR;
		} else {
			Cv[ pc ] = ( alpha * tR ) + ( beta * Cv[ pc ] );
		}
		Cv[ pc + 1 ] = 0.0;
	}

	const nb = N - ( N % 2 );
	if ( upper ) {
		for ( j = 0; j < nb; j += 2 ) {
			pb0 = oA + ( j * ar );
			pb1 = pb0 + ar;

			// Full 2x2 tiles strictly above the diagonal (rows i,i+1 with i+1 < j).
			for ( i = 0; i + 2 <= j; i += 2 ) {
				c00R = 0.0; c00I = 0.0; c10R = 0.0; c10I = 0.0;
				c01R = 0.0; c01I = 0.0; c11R = 0.0; c11I = 0.0;
				pa0 = oA + ( i * ar );
				pa1 = pa0 + ar;
				for ( l = 0; l < K; l++ ) {
					pak = l * ak;
					a0R = Av[ pa0 + pak ]; a0I = csa * Av[ pa0 + pak + 1 ];
					a1R = Av[ pa1 + pak ]; a1I = csa * Av[ pa1 + pak + 1 ];
					b0R = Av[ pb0 + pak ]; b0I = csb * Av[ pb0 + pak + 1 ];
					b1R = Av[ pb1 + pak ]; b1I = csb * Av[ pb1 + pak + 1 ];
					c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
					c10R += ( a1R * b0R ) - ( a1I * b0I ); c10I += ( a1R * b0I ) + ( a1I * b0R );
					c01R += ( a0R * b1R ) - ( a0I * b1I ); c01I += ( a0R * b1I ) + ( a0I * b1R );
					c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
				}
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				if ( beta === 0.0 ) {
					Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I );
					Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I );
					Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I );
					Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I );
				} else {
					tR = Cv[ pc ]; tI = Cv[ pc + 1 ]; Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 ]; tI = Cv[ pc + sc1 + 1 ]; Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc2 ]; tI = Cv[ pc + sc2 + 1 ]; Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 + sc2 ]; tI = Cv[ pc + sc1 + sc2 + 1 ]; Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I ) + mixed.rmulIm( beta, tR, tI );
				}
			}

			// Diagonal-straddling fringe for columns j, j+1 (scalar, exact bounds).
			for ( ii = i; ii < j; ii++ ) {
				offdiag( ii, j );
			}
			for ( ii = i; ii < j + 1; ii++ ) {
				offdiag( ii, j + 1 );
			}
		}

		// Remainder column (N odd): full column, exact triangle bounds.
		for ( j = nb; j < N; j++ ) {
			for ( ii = 0; ii < j; ii++ ) {
				offdiag( ii, j );
			}
		}
	} else {
		for ( j = 0; j < nb; j += 2 ) {
			pb0 = oA + ( j * ar );
			pb1 = pb0 + ar;

			// Diagonal block (rows j..j+1 within columns j, j+1; the diagonal is done).
			offdiag( j + 1, j );

			// Full 2x2 tiles strictly below the diagonal block (rows i>=j+2).
			for ( i = j + 2; i + 2 <= N; i += 2 ) {
				c00R = 0.0; c00I = 0.0; c10R = 0.0; c10I = 0.0;
				c01R = 0.0; c01I = 0.0; c11R = 0.0; c11I = 0.0;
				pa0 = oA + ( i * ar );
				pa1 = pa0 + ar;
				for ( l = 0; l < K; l++ ) {
					pak = l * ak;
					a0R = Av[ pa0 + pak ]; a0I = csa * Av[ pa0 + pak + 1 ];
					a1R = Av[ pa1 + pak ]; a1I = csa * Av[ pa1 + pak + 1 ];
					b0R = Av[ pb0 + pak ]; b0I = csb * Av[ pb0 + pak + 1 ];
					b1R = Av[ pb1 + pak ]; b1I = csb * Av[ pb1 + pak + 1 ];
					c00R += ( a0R * b0R ) - ( a0I * b0I ); c00I += ( a0R * b0I ) + ( a0I * b0R );
					c10R += ( a1R * b0R ) - ( a1I * b0I ); c10I += ( a1R * b0I ) + ( a1I * b0R );
					c01R += ( a0R * b1R ) - ( a0I * b1I ); c01I += ( a0R * b1I ) + ( a0I * b1R );
					c11R += ( a1R * b1R ) - ( a1I * b1I ); c11I += ( a1R * b1I ) + ( a1I * b1R );
				}
				pc = oC + ( i * sc1 ) + ( j * sc2 );
				if ( beta === 0.0 ) {
					Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I );
					Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I );
					Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I );
					Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I );
				} else {
					tR = Cv[ pc ]; tI = Cv[ pc + 1 ]; Cv[ pc ] = mixed.rmulRe( alpha, c00R, c00I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + 1 ] = mixed.rmulIm( alpha, c00R, c00I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 ]; tI = Cv[ pc + sc1 + 1 ]; Cv[ pc + sc1 ] = mixed.rmulRe( alpha, c10R, c10I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + 1 ] = mixed.rmulIm( alpha, c10R, c10I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc2 ]; tI = Cv[ pc + sc2 + 1 ]; Cv[ pc + sc2 ] = mixed.rmulRe( alpha, c01R, c01I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc2 + 1 ] = mixed.rmulIm( alpha, c01R, c01I ) + mixed.rmulIm( beta, tR, tI );
					tR = Cv[ pc + sc1 + sc2 ]; tI = Cv[ pc + sc1 + sc2 + 1 ]; Cv[ pc + sc1 + sc2 ] = mixed.rmulRe( alpha, c11R, c11I ) + mixed.rmulRe( beta, tR, tI ); Cv[ pc + sc1 + sc2 + 1 ] = mixed.rmulIm( alpha, c11R, c11I ) + mixed.rmulIm( beta, tR, tI );
				}
			}

			// Remainder rows i..N-1 for columns j, j+1 (scalar).
			for ( ii = i; ii < N; ii++ ) {
				offdiag( ii, j );
			}
			for ( ii = i; ii < N; ii++ ) {
				offdiag( ii, j + 1 );
			}
		}

		// Remainder column (N odd): only its diagonal cell, already done.
	}
	return C;

	// Off-diagonal cell (ii,jj): C(ii,jj) = alpha*sum + beta*C(ii,jj).
	/**
	* Computes and stores one off-diagonal entry C(ii,jj).
	*
	* @private
	* @param {number} ii - row index of `C` (0-based)
	* @param {number} jj - column index of `C` (0-based)
	*/
	function offdiag( ii, jj ) {
		let cR, cI, aR, aI, bR, bI, p, ll;
		const pi = oA + ( ii * ar );
		const pj = oA + ( jj * ar );
		cR = 0.0;
		cI = 0.0;
		for ( ll = 0; ll < K; ll++ ) {
			p = ll * ak;
			aR = Av[ pi + p ]; aI = csa * Av[ pi + p + 1 ];
			bR = Av[ pj + p ]; bI = csb * Av[ pj + p + 1 ];
			cR += ( aR * bR ) - ( aI * bI );
			cI += ( aR * bI ) + ( aI * bR );
		}
		const d = oC + ( ii * sc1 ) + ( jj * sc2 );
		if ( beta === 0.0 ) {
			Cv[ d ] = mixed.rmulRe( alpha, cR, cI );
			Cv[ d + 1 ] = mixed.rmulIm( alpha, cR, cI );
		} else {
			const oR = Cv[ d ];
			const oI = Cv[ d + 1 ];
			Cv[ d ] = mixed.rmulRe( alpha, cR, cI ) + mixed.rmulRe( beta, oR, oI );
			Cv[ d + 1 ] = mixed.rmulIm( alpha, cR, cI ) + mixed.rmulIm( beta, oR, oI );
		}
	}
}


// EXPORTS //

export default zherk;
