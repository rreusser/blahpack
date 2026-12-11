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
* Reorders the Schur factorization of a complex matrix A = Q·T·Qᴴ, so that
* the diagonal element of T with row index IFST is moved to row ILST.
*
* The Schur form T is reordered by a unitary similarity transformation
* Zᴴ · T · Z, and optionally the matrix Q of Schur vectors is updated by
* postmultiplication with Z.
*
* In the complex case, T is upper triangular (no 2x2 blocks), so this is
* simpler than the real case (dtrexc).
*
* Note: IFST and ILST are 1-based (Fortran convention).
*
* @param {('none'|'update')} compq - `'update'` to update Q, `'none'` to not update Q
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Complex128Array} T - the upper triangular Schur matrix
* @param {integer} strideT1 - stride of the first dimension of T (complex elements)
* @param {integer} strideT2 - stride of the second dimension of T (complex elements)
* @param {NonNegativeInteger} offsetT - starting index for T (complex elements)
* @param {Complex128Array} Q - unitary matrix (updated if compq=`'update'`)
* @param {integer} strideQ1 - stride of the first dimension of Q (complex elements)
* @param {integer} strideQ2 - stride of the second dimension of Q (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
* @param {integer} ifst - row index of the element to move (0-based)
* @param {integer} ilst - target row index (0-based)
* @throws {TypeError} first argument must be one of the following: "none", "update"
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} eleventh argument is invalid (rejected when `( ( ifst + 1 ) < 1 || ( ifst + 1 ) > N ) && N > 0`)
* @throws {RangeError} twelfth argument is invalid (rejected when `( ( ilst + 1 ) < 1 || ( ilst + 1 ) > N ) && N > 0`)
* @throws {TypeError} if a string argument is not a valid option
* @returns {integer} info - 0 on success
*/
function ztrexc( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst ) { // eslint-disable-line max-len, max-params
	if ( compq !== 'none' && compq !== 'update' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "none", "update". Value: `%s`.', compq ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ( ifst + 1 ) < 1 || ( ifst + 1 ) > N ) && N > 0 ) {
		throw new RangeError( format( 'invalid argument. Eleventh argument is invalid (rejected when `( ( ifst + 1 ) < 1 || ( ifst + 1 ) > N ) && N > 0`). Value: `%d`.', ifst ) );
	}
	if ( ( ( ilst + 1 ) < 1 || ( ilst + 1 ) > N ) && N > 0 ) {
		throw new RangeError( format( 'invalid argument. Twelfth argument is invalid (rejected when `( ( ilst + 1 ) < 1 || ( ilst + 1 ) > N ) && N > 0`). Value: `%d`.', ilst ) );
	}
	return base( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst ); // eslint-disable-line max-len
}


// EXPORTS //

export default ztrexc;
