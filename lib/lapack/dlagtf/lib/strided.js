/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Computes an LU factorization of the matrix (T - λ·I), where T is an
* n-by-n tridiagonal matrix and λ is a scalar, as T - λ·I = PLU.
*
* P is a permutation matrix, L is a unit lower tridiagonal matrix with at most
* one non-zero sub-diagonal element per column, and U is an upper triangular
* matrix with at most two non-zero super-diagonal elements per column.
*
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
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {integer} info: 0 = success, <0 = illegal argument
*/
function dlagtf( N, a, strideA, offsetA, lambda, b, strideB, offsetB, c, strideC, offsetC, tol, d, strideD, offsetD, IN, strideIN, offsetIN ) { // eslint-disable-line max-len, max-params
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( N, a, strideA, offsetA, lambda, b, strideB, offsetB, c, strideC, offsetC, tol, d, strideD, offsetD, IN, strideIN, offsetIN ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlagtf;
