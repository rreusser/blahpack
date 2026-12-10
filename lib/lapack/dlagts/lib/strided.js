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
* Solves the system (T - λ·I)·x = y or (T - λ·I)ᵀ·x = y using
* the LU factorization computed by dlagtf.
*
* @param {integer} job - 1: solve (T-lambda*I)x=y, no perturbation;
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} a - diagonal of U from dlagtf, length N
* @param {integer} strideA - stride for a
* @param {NonNegativeInteger} offsetA - offset for a
* @param {Float64Array} b - first super-diagonal of U from dlagtf, length N-1
* @param {integer} strideB - stride for b
* @param {NonNegativeInteger} offsetB - offset for b
* @param {Float64Array} c - sub-diagonal of L from dlagtf, length N-1
* @param {integer} strideC - stride for c
* @param {NonNegativeInteger} offsetC - offset for c
* @param {Float64Array} d - second super-diagonal of U from dlagtf, length N-2
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - offset for d
* @param {Int32Array} IN - on entry, IN as returned from dlagtf, length N: for 0 <= k < N-1, IN[k] = 1 if rows k and k+1 were interchanged at step k, else 0; IN[N-1] (dlagtf's 0-based index of the first small diagonal element of U, or -1 if none) is not read
* @param {integer} strideIN - stride for IN
* @param {NonNegativeInteger} offsetIN - offset for IN
* @param {Float64Array} y - right-hand side (overwritten with solution), length N
* @param {integer} strideY - stride for y
* @param {NonNegativeInteger} offsetY - offset for y
* @param {Float64Array} tol - input/output (length-1 array): with JOB < 0, TOL should be the minimum perturbation to be made to very small diagonal elements of U
* @throws {RangeError} first argument is invalid (rejected when `abs( job ) > 2 || job === 0`)
* @throws {RangeError} second argument must be a nonnegative integer
* @returns {integer} status code (0 = success)
*/
function dlagts( job, N, a, strideA, offsetA, b, strideB, offsetB, c, strideC, offsetC, d, strideD, offsetD, IN, strideIN, offsetIN, y, strideY, offsetY, tol ) { // eslint-disable-line max-len, max-params
	if ( Math.abs( job ) > 2 || job === 0 ) {
		throw new RangeError( format( 'invalid argument. First argument is invalid (rejected when `abs( job ) > 2 || job === 0`). Value: `%d`.', job ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( job, N, a, strideA, offsetA, b, strideB, offsetB, c, strideC, offsetC, d, strideD, offsetD, IN, strideIN, offsetIN, y, strideY, offsetY, tol ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlagts;
