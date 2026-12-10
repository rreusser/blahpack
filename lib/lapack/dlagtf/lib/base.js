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
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );


// MAIN //

/**
* Computes an LU factorization of the matrix (T - λ·I), where T is an
* n-by-n tridiagonal matrix and λ is a scalar, as T - λ·I = PLU.
*
* P is a permutation matrix, L is a unit lower tridiagonal matrix with at most
* one non-zero sub-diagonal element per column, and U is an upper triangular
* matrix with at most two non-zero super-diagonal elements per column.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} a - diagonal elements (overwritten with U diagonal), length N
* @param {integer} strideA - stride for a
* @param {NonNegativeInteger} offsetA - offset for a
* @param {number} lambda - scalar lambda
* @param {Float64Array} b - super-diagonal elements (overwritten with U super-diagonal), length N-1
* @param {integer} strideB - stride for b
* @param {NonNegativeInteger} offsetB - offset for b
* @param {Float64Array} c - sub-diagonal elements (overwritten with L sub-diagonal), length N-1
* @param {integer} strideC - stride for c
* @param {NonNegativeInteger} offsetC - offset for c
* @param {number} tol - relative tolerance for near-singularity detection
* @param {Float64Array} d - second super-diagonal of U, length N-2
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - offset for d
* @param {Int32Array} IN - on exit, the interchange flags and the small-pivot position, length N: for 0 <= k < N-1, IN[k] = 1 if rows k and k+1 were interchanged at step k, else 0 (as the reference); IN[N-1] is the 0-based index j of the first diagonal element of U with |u(j,j)| <= norm(row j of (T - lambda*I)) * max(tol, eps), or -1 if there is none (the reference's IN(N) is 1-based, with 0 for none)
* @param {integer} strideIN - stride for IN
* @param {NonNegativeInteger} offsetIN - offset for IN
* @returns {integer} info: 0 = success, <0 = illegal argument
*/
function dlagtf( N, a, strideA, offsetA, lambda, b, strideB, offsetB, c, strideC, offsetC, tol, d, strideD, offsetD, IN, strideIN, offsetIN ) { // eslint-disable-line max-len, max-params
	let scale1, scale2, mult, piv1, piv2, temp, pa, pb, pc, pd, pi, k;

	if ( N === 0 ) {
		return 0;
	}

	a[ offsetA ] -= lambda;
	IN[ offsetIN + ( N - 1 ) * strideIN ] = -1;

	if ( N === 1 ) {
		if ( a[ offsetA ] === 0.0 ) {
			IN[ offsetIN ] = 0; // the reference's IN(1) = 1
		}
		return 0;
	}

	const tl = maxnum( tol, EPS );

	// Pointers for k=0
	pa = offsetA;
	pb = offsetB;
	pc = offsetC;
	pd = offsetD;
	pi = offsetIN;

	scale1 = Math.abs( a[ pa ] ) + Math.abs( b[ pb ] );

	for ( k = 0; k < N - 1; k++ ) {
		a[ pa + strideA ] -= lambda;
		scale2 = Math.abs( c[ pc ] ) + Math.abs( a[ pa + strideA ] );
		if ( k < N - 2 ) {
			scale2 += Math.abs( b[ pb + strideB ] );
		}
		if ( a[ pa ] === 0.0 ) {
			piv1 = 0.0;
		} else {
			piv1 = Math.abs( a[ pa ] ) / scale1;
		}
		if ( c[ pc ] === 0.0 ) {
			IN[ pi ] = 0;
			piv2 = 0.0;
			scale1 = scale2;
			if ( k < N - 2 ) {
				d[ pd ] = 0.0;
			}
		} else {
			piv2 = Math.abs( c[ pc ] ) / scale2;
			if ( piv2 <= piv1 ) {
				IN[ pi ] = 0;
				scale1 = scale2;
				c[ pc ] = c[ pc ] / a[ pa ];
				a[ pa + strideA ] -= c[ pc ] * b[ pb ];
				if ( k < N - 2 ) {
					d[ pd ] = 0.0;
				}
			} else {
				IN[ pi ] = 1;
				mult = a[ pa ] / c[ pc ];
				a[ pa ] = c[ pc ];
				temp = a[ pa + strideA ];
				a[ pa + strideA ] = b[ pb ] - mult * temp;
				if ( k < N - 2 ) {
					d[ pd ] = b[ pb + strideB ];
					b[ pb + strideB ] = -mult * d[ pd ];
				}
				b[ pb ] = temp;
				c[ pc ] = mult;
			}
		}
		if ( maxnum( piv1, piv2 ) <= tl && IN[ offsetIN + ( N - 1 ) * strideIN ] === -1 ) {
			IN[ offsetIN + ( N - 1 ) * strideIN ] = k; // the reference's K, 0-based
		}

		pa += strideA;
		pb += strideB;
		pc += strideC;
		if ( k < N - 2 ) {
			pd += strideD;
		}
		pi += strideIN;
	}
	if ( Math.abs( a[ pa ] ) <= scale1 * tl && IN[ offsetIN + ( N - 1 ) * strideIN ] === -1 ) {
		IN[ offsetIN + ( N - 1 ) * strideIN ] = N - 1; // the reference's N, 0-based
	}

	return 0;
}


// EXPORTS //

export default dlagtf;
