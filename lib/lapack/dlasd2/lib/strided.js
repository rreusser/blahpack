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
* Merge two sets of singular values in bidiagonal SVD divide and conquer.
*
* @param {integer} nl - the row dimension of the upper block.
* @param {integer} nr - the row dimension of the lower block.
* @param {integer} sqre - = 0: the lower block is an NR-by-NR square matrix. = 1: the lower block is an NR-by-(NR+1) rectangular matrix.
* @param {Int32Array} K - output array; `K[0]` set to dimension of non-deflated matrix
* @param {Float64Array} d - input array
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} z - input array
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {number} alpha - scalar constant
* @param {number} beta - scalar constant
* @param {Float64Array} U - input matrix
* @param {integer} strideU1 - stride of the first dimension of `U`
* @param {integer} strideU2 - stride of the second dimension of `U`
* @param {NonNegativeInteger} offsetU - starting index for `U`
* @param {Float64Array} VT - input matrix
* @param {integer} strideVT1 - stride of the first dimension of `VT`
* @param {integer} strideVT2 - stride of the second dimension of `VT`
* @param {NonNegativeInteger} offsetVT - starting index for `VT`
* @param {Float64Array} DSIGMA - input array
* @param {integer} strideDSIGMA - stride length for `DSIGMA`
* @param {NonNegativeInteger} offsetDSIGMA - starting index for `DSIGMA`
* @param {Float64Array} U2 - input matrix
* @param {integer} strideU21 - stride of the first dimension of `U2`
* @param {integer} strideU22 - stride of the second dimension of `U2`
* @param {NonNegativeInteger} offsetU2 - starting index for `U2`
* @param {Float64Array} VT2 - input matrix
* @param {integer} strideVT21 - stride of the first dimension of `VT2`
* @param {integer} strideVT22 - stride of the second dimension of `VT2`
* @param {NonNegativeInteger} offsetVT2 - starting index for `VT2`
* @param {Int32Array} IDXP - output: 0-based permutation placing the non-deflated values of `d` first and the deflated ones last, in entries 1 to N-1 (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDXP - stride length for `IDXP`
* @param {NonNegativeInteger} offsetIDXP - starting index for `IDXP`
* @param {Int32Array} IDX - output: in entries 1 to N-1, the 0-based permutation (from `dlamrg`) that sorts entries 1 to N-1 of `DSIGMA`, counted from entry 1, so `IDX[i]` names entry `IDX[i] + 1` (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDX - stride length for `IDX`
* @param {NonNegativeInteger} offsetIDX - starting index for `IDX`
* @param {Int32Array} IDXC - output: 0-based permutation arranging the columns of `U` (rows of `VT`) by type, in entries 1 to N-1 (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDXC - stride length for `IDXC`
* @param {NonNegativeInteger} offsetIDXC - starting index for `IDXC`
* @param {Int32Array} IDXQ - input/output: 0-based permutation sorting each sub-problem (the reference's is 1-based): entries 0 to NL-1 sort the upper block and entries NL+1 to N-1 the lower one, each counting from 0 within its block; overwritten
* @param {integer} strideIDXQ - stride length for `IDXQ`
* @param {NonNegativeInteger} offsetIDXQ - starting index for `IDXQ`
* @param {Int32Array} COLTYP - output array
* @param {integer} strideCOLTYP - stride length for `COLTYP`
* @param {NonNegativeInteger} offsetCOLTYP - starting index for `COLTYP`
* @throws {RangeError} first argument is invalid (rejected when `nl < 1`)
* @throws {RangeError} second argument is invalid (rejected when `nr < 1`)
* @throws {RangeError} third argument is invalid (rejected when `sqre !== 1 && sqre !== 0`)
* @returns {integer} status code (0 = success)
*/
function dlasd2( nl, nr, sqre, K, d, strideD, offsetD, z, strideZ, offsetZ, alpha, beta, U, strideU1, strideU2, offsetU, VT, strideVT1, strideVT2, offsetVT, DSIGMA, strideDSIGMA, offsetDSIGMA, U2, strideU21, strideU22, offsetU2, VT2, strideVT21, strideVT22, offsetVT2, IDXP, strideIDXP, offsetIDXP, IDX, strideIDX, offsetIDX, IDXC, strideIDXC, offsetIDXC, IDXQ, strideIDXQ, offsetIDXQ, COLTYP, strideCOLTYP, offsetCOLTYP ) { // eslint-disable-line max-len, max-params
	if ( nl < 1 ) {
		throw new RangeError( format( 'invalid argument. First argument is invalid (rejected when `nl < 1`). Value: `%d`.', nl ) );
	}
	if ( nr < 1 ) {
		throw new RangeError( format( 'invalid argument. Second argument is invalid (rejected when `nr < 1`). Value: `%d`.', nr ) );
	}
	if ( sqre !== 1 && sqre !== 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument is invalid (rejected when `sqre !== 1 && sqre !== 0`). Value: `%d`.', sqre ) );
	}
	return base( nl, nr, sqre, K, d, strideD, offsetD, z, strideZ, offsetZ, alpha, beta, U, strideU1, strideU2, offsetU, VT, strideVT1, strideVT2, offsetVT, DSIGMA, strideDSIGMA, offsetDSIGMA, U2, strideU21, strideU22, offsetU2, VT2, strideVT21, strideVT22, offsetVT2, IDXP, strideIDXP, offsetIDXP, IDX, strideIDX, offsetIDX, IDXC, strideIDXC, offsetIDXC, IDXQ, strideIDXQ, offsetIDXQ, COLTYP, strideCOLTYP, offsetCOLTYP ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlasd2;
