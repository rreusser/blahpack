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
* Merges the two sets of eigenvalues together into a single sorted set, then tries to deflate the size of the problem.
*
* @param {Int32Array} k - output (length-1 array): the number of non-deflated eigenvalues, and the order of the related secular equation
* @param {NonNegativeInteger} N - dimension of the symmetric tridiagonal matrix
* @param {NonNegativeInteger} n1 - location of the last eigenvalue in the leading sub-matrix
* @param {Float64Array} d - eigenvalues of the two submatrices (length N)
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} Q - eigenvectors of two submatrices (N-by-N)
* @param {integer} strideQ1 - stride of the first dimension of `Q`
* @param {integer} strideQ2 - stride of the second dimension of `Q`
* @param {NonNegativeInteger} offsetQ - starting index for `Q`
* @param {Int32Array} INDXQ - 0-based permutation sorting each sub-problem (length N): entries `0..N1-1` index the first half and `0..N-N1-1` the second; on exit the second half is shifted by `N1` to index the whole problem (the reference's is 1-based)
* @param {integer} strideINDXQ - stride length for `INDXQ`
* @param {NonNegativeInteger} offsetINDXQ - starting index for `INDXQ`
* @param {Float64Array} rho - input/output (length-1 array): off-diagonal element associated with the rank-1 cut
* @param {Float64Array} z - updating vector (length N)
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {Float64Array} DLAMBDA - output: first K eigenvalues for the secular equation (length N)
* @param {integer} strideDLAMBDA - stride length for `DLAMBDA`
* @param {NonNegativeInteger} offsetDLAMBDA - starting index for `DLAMBDA`
* @param {Float64Array} w - output: first K values of the deflation-altered z-vector (length N)
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} Q2 - output: copy of eigenvectors for matrix multiply
* @param {integer} strideQ21 - stride length for `Q2`
* @param {NonNegativeInteger} offsetQ2 - starting index for `Q2`
* @param {Int32Array} INDX - output: 0-based permutation sorting `DLAMBDA` (length N)
* @param {integer} strideINDX - stride length for `INDX`
* @param {NonNegativeInteger} offsetINDX - starting index for `INDX`
* @param {Int32Array} INDXC - output: 0-based permutation arranging the columns of `Q` by type (length N)
* @param {integer} strideINDXC - stride length for `INDXC`
* @param {NonNegativeInteger} offsetINDXC - starting index for `INDXC`
* @param {Int32Array} INDXP - output: 0-based permutation placing the deflated values at the end (length N)
* @param {integer} strideINDXP - stride length for `INDXP`
* @param {NonNegativeInteger} offsetINDXP - starting index for `INDXP`
* @param {Int32Array} COLTYP - output: column type labels (length N)
* @param {integer} strideCOLTYP - stride length for `COLTYP`
* @param {NonNegativeInteger} offsetCOLTYP - starting index for `COLTYP`
* @throws {RangeError} second argument must be a nonnegative integer
* @throws {RangeError} third argument is invalid (rejected when `min( 1, trunc( N / 2 ) ) > n1 || trunc( N / 2 ) < n1`)
* @returns {integer} status code (0 = success)
*/
function dlaed2( k, N, n1, d, strideD, offsetD, Q, strideQ1, strideQ2, offsetQ, INDXQ, strideINDXQ, offsetINDXQ, rho, z, strideZ, offsetZ, DLAMBDA, strideDLAMBDA, offsetDLAMBDA, w, strideW, offsetW, Q2, strideQ21, offsetQ2, INDX, strideINDX, offsetINDX, INDXC, strideINDXC, offsetINDXC, INDXP, strideINDXP, offsetINDXP, COLTYP, strideCOLTYP, offsetCOLTYP ) { // eslint-disable-line max-len, max-params
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( Math.min( 1, Math.trunc( N / 2 ) ) > n1 || Math.trunc( N / 2 ) < n1 ) {
		throw new RangeError( format( 'invalid argument. Third argument is invalid (rejected when `min( 1, trunc( N / 2 ) ) > n1 || trunc( N / 2 ) < n1`). Value: `%d`.', n1 ) );
	}
	return base( k, N, n1, d, strideD, offsetD, Q, strideQ1, strideQ2, offsetQ, INDXQ, strideINDXQ, offsetINDXQ, rho, z, strideZ, offsetZ, DLAMBDA, strideDLAMBDA, offsetDLAMBDA, w, strideW, offsetW, Q2, strideQ21, offsetQ2, INDX, strideINDX, offsetINDX, INDXC, strideINDXC, offsetINDXC, INDXP, strideINDXP, offsetINDXP, COLTYP, strideCOLTYP, offsetCOLTYP ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlaed2;
