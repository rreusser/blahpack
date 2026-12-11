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

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Reduces a pair of real matrices (A, B) to generalized upper Hessenberg
* form using orthogonal transformations.
*
* @param {('none'|'initialize'|'update')} compq - `'none'`, `'initialize'`, or `'update'`
* @param {('none'|'initialize'|'update')} compz - `'none'`, `'initialize'`, or `'update'`
* @param {NonNegativeInteger} N - order of the matrices A and B
* @param {integer} ilo - ilo (0-based)
* @param {integer} ihi - ihi (0-based)
* @param {Float64Array} A - input/output matrix A
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} B - input/output matrix B
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Float64Array} Q - input/output matrix Q
* @param {integer} strideQ1 - stride of the first dimension of `Q`
* @param {integer} strideQ2 - stride of the second dimension of `Q`
* @param {NonNegativeInteger} offsetQ - starting index for `Q`
* @param {Float64Array} Z - input/output matrix Z
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @throws {TypeError} first argument must be one of the following: "initialize", "none", "update"
* @throws {TypeError} second argument must be one of the following: "initialize", "none", "update"
* @throws {RangeError} third argument must be a nonnegative integer
* @throws {RangeError} fourth argument is invalid (rejected when `( ilo + 1 ) < 1`)
* @throws {RangeError} fifth argument is invalid (rejected when `( ihi + 1 ) > N || ( ihi + 1 ) < ( ilo + 1 ) - 1`)
* @returns {integer} status code (0 = success)
*/
function dgghrd( compq, compz, N, ilo, ihi, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ ) {
	if ( compq !== 'initialize' && compq !== 'none' && compq !== 'update' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "initialize", "none", "update". Value: `%s`.', compq ) );
	}
	if ( compz !== 'initialize' && compz !== 'none' && compz !== 'update' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "initialize", "none", "update". Value: `%s`.', compz ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument is invalid (rejected when `( ilo + 1 ) < 1`). Value: `%d`.', ilo ) );
	}
	if ( ( ihi + 1 ) > N || ( ihi + 1 ) < ( ilo + 1 ) - 1 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument is invalid (rejected when `( ihi + 1 ) > N || ( ihi + 1 ) < ( ilo + 1 ) - 1`). Value: `%d`.', ihi ) );
	}
	return base( compq, compz, N, ilo, ihi, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ );
}


// EXPORTS //

export default dgghrd;
