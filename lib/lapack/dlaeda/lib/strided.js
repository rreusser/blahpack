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
* Computes the Z vector determining the rank-one modification of the diagonal matrix used by DSTEDC.
*
* @param {NonNegativeInteger} N - number of columns
* @param {integer} tlvls - the total number of merging levels in the overall divide and conquer tree.
* @param {integer} curlvl - the current level in the overall merge routine, 0 <= curlvl <= tlvls.
* @param {integer} curpbm - the current problem in the current level in the overall merge routine (counting from upper left to lower right).
* @param {Int32Array} PRMPTR - 0-based offsets into `PERM`, one per sub-problem of the merge tree (the reference's are 1-based); differences between consecutive entries are the sub-problem sizes
* @param {integer} stridePRMPTR - stride length for `PRMPTR`
* @param {NonNegativeInteger} offsetPRMPTR - starting index for `PRMPTR`
* @param {Int32Array} PERM - 0-based permutations of the rows of each sub-problem from deflation and sorting (the reference's are 1-based)
* @param {integer} stridePERM - stride length for `PERM`
* @param {NonNegativeInteger} offsetPERM - starting index for `PERM`
* @param {Int32Array} GIVPTR - 0-based offsets into the columns of `GIVCOL`/`GIVNUM`, one per sub-problem (the reference's are 1-based); differences between consecutive entries are the numbers of rotations
* @param {integer} strideGIVPTR - stride length for `GIVPTR`
* @param {NonNegativeInteger} offsetGIVPTR - starting index for `GIVPTR`
* @param {Int32Array} GIVCOL - 2-by-* matrix of the 0-based row pairs (within each sub-problem) of the Givens rotations in the merge tree (the reference's are 1-based)
* @param {integer} strideGIVCOL1 - stride of the first dimension of `GIVCOL`
* @param {integer} strideGIVCOL2 - stride of the second dimension of `GIVCOL`
* @param {NonNegativeInteger} offsetGIVCOL - starting index for `GIVCOL`
* @param {Float64Array} GIVNUM - input matrix
* @param {integer} strideGIVNUM1 - stride of the first dimension of `GIVNUM`
* @param {integer} strideGIVNUM2 - stride of the second dimension of `GIVNUM`
* @param {NonNegativeInteger} offsetGIVNUM - starting index for `GIVNUM`
* @param {Float64Array} q - input array
* @param {integer} strideQ - stride length for `q`
* @param {NonNegativeInteger} offsetQ - starting index for `q`
* @param {Int32Array} QPTR - 0-based offsets into `q`, one per sub-block (the reference's are 1-based); differences between consecutive entries are the sub-block sizes squared
* @param {integer} strideQPTR - stride length for `QPTR`
* @param {NonNegativeInteger} offsetQPTR - starting index for `QPTR`
* @param {Float64Array} z - input array
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {Float64Array} ZTEMP - output array
* @param {integer} strideZTEMP - stride length for `ZTEMP`
* @param {NonNegativeInteger} offsetZTEMP - starting index for `ZTEMP`
* @throws {RangeError} first argument must be a nonnegative integer
* @returns {integer} status code (0 = success)
*/
function dlaeda( N, tlvls, curlvl, curpbm, PRMPTR, stridePRMPTR, offsetPRMPTR, PERM, stridePERM, offsetPERM, GIVPTR, strideGIVPTR, offsetGIVPTR, GIVCOL, strideGIVCOL1, strideGIVCOL2, offsetGIVCOL, GIVNUM, strideGIVNUM1, strideGIVNUM2, offsetGIVNUM, q, strideQ, offsetQ, QPTR, strideQPTR, offsetQPTR, z, strideZ, offsetZ, ZTEMP, strideZTEMP, offsetZTEMP ) { // eslint-disable-line max-len, max-params
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( N, tlvls, curlvl, curpbm, PRMPTR, stridePRMPTR, offsetPRMPTR, PERM, stridePERM, offsetPERM, GIVPTR, strideGIVPTR, offsetGIVPTR, GIVCOL, strideGIVCOL1, strideGIVCOL2, offsetGIVCOL, GIVNUM, strideGIVNUM1, strideGIVNUM2, offsetGIVNUM, q, strideQ, offsetQ, QPTR, strideQPTR, offsetQPTR, z, strideZ, offsetZ, ZTEMP, strideZTEMP, offsetZTEMP ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlaeda;
