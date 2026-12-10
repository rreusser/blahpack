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

import { stride2offset, isLayout, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Merges the two sets of singular values together into a single sorted set, then tries to deflate.
*
* @param {Layout} order - storage layout (`row-major` or `column-major`)
* @param {integer} NL - row dimension of the upper block (>= 1)
* @param {integer} NR - row dimension of the lower block (>= 1)
* @param {integer} SQRE - 0 if lower block is square, 1 if rectangular
* @param {Int32Array} K - output array; `K[0]` set to dimension of non-deflated matrix
* @param {Float64Array} D - singular values (length N)
* @param {integer} strideD - stride length for `D`
* @param {Float64Array} Z - updating row vector (length N)
* @param {integer} strideZ - stride length for `Z`
* @param {number} ALPHA - diagonal element associated with the added row
* @param {number} BETA - off-diagonal element associated with the added row
* @param {Float64Array} U - left singular vectors (N x N)
* @param {PositiveInteger} LDU - leading dimension of U
* @param {Float64Array} VT - right singular vectors (M x M)
* @param {PositiveInteger} LDVT - leading dimension of VT
* @param {Float64Array} DSIGMA - output singular values (length N)
* @param {integer} strideDSIGMA - stride length for `DSIGMA`
* @param {Float64Array} U2 - output left singular vectors copy (N x N)
* @param {PositiveInteger} LDU2 - leading dimension of U2
* @param {Float64Array} VT2 - output right singular vectors copy (M x M)
* @param {PositiveInteger} LDVT2 - leading dimension of VT2
* @param {Int32Array} IDXP - output: 0-based permutation placing the non-deflated values of `d` first and the deflated ones last, in entries 1 to N-1 (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDXP - stride length for `IDXP`
* @param {Int32Array} IDX - output: in entries 1 to N-1, the 0-based permutation (from `dlamrg`) that sorts entries 1 to N-1 of `DSIGMA`, counted from entry 1, so `IDX[i]` names entry `IDX[i] + 1` (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDX - stride length for `IDX`
* @param {Int32Array} IDXC - output: 0-based permutation arranging the columns of `U` (rows of `VT`) by type, in entries 1 to N-1 (the reference's is 1-based); entry 0 is not referenced
* @param {integer} strideIDXC - stride length for `IDXC`
* @param {Int32Array} IDXQ - input/output: 0-based permutation sorting each sub-problem (the reference's is 1-based): entries 0 to NL-1 sort the upper block and entries NL+1 to N-1 the lower one, each counting from 0 within its block; overwritten
* @param {integer} strideIDXQ - stride length for `IDXQ`
* @param {Int32Array} COLTYP - column type array (length max(N,4))
* @param {integer} strideCOLTYP - stride length for `COLTYP`
* @throws {TypeError} first argument must be a valid order
* @throws {RangeError} second argument is invalid (rejected when `NL < 1`)
* @throws {RangeError} third argument is invalid (rejected when `NR < 1`)
* @throws {RangeError} fourth argument is invalid (rejected when `SQRE !== 1 && SQRE !== 0`)
* @throws {RangeError} thirteenth argument must be greater than or equal to `NL + NR + 1`
* @throws {RangeError} fifteenth argument must be greater than or equal to `NL + NR + 1 + SQRE`
* @throws {RangeError} nineteenth argument must be greater than or equal to `NL + NR + 1`
* @throws {RangeError} twenty-first argument must be greater than or equal to `NL + NR + 1 + SQRE` (column-major)
* @throws {RangeError} twenty-first argument must be greater than or equal to `max( 1, NL + NR + 1 )` (row-major)
* @returns {integer} info - 0 on success
*/
function dlasd2( order, NL, NR, SQRE, K, D, strideD, Z, strideZ, ALPHA, BETA, U, LDU, VT, LDVT, DSIGMA, strideDSIGMA, U2, LDU2, VT2, LDVT2, IDXP, strideIDXP, IDX, strideIDX, IDXC, strideIDXC, IDXQ, strideIDXQ, COLTYP, strideCOLTYP ) {
	let sv21, sv22, su1, su2, sv1, sv2, s21, s22;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( NL < 1 ) {
		throw new RangeError( format( 'invalid argument. Second argument is invalid (rejected when `NL < 1`). Value: `%d`.', NL ) );
	}
	if ( NR < 1 ) {
		throw new RangeError( format( 'invalid argument. Third argument is invalid (rejected when `NR < 1`). Value: `%d`.', NR ) );
	}
	if ( SQRE !== 1 && SQRE !== 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument is invalid (rejected when `SQRE !== 1 && SQRE !== 0`). Value: `%d`.', SQRE ) );
	}
	if ( LDU < NL + NR + 1 ) {
		throw new RangeError( format( 'invalid argument. Thirteenth argument must be greater than or equal to %d. Value: `%d`.', NL + NR + 1, LDU ) );
	}
	if ( LDVT < NL + NR + 1 + SQRE ) {
		throw new RangeError( format( 'invalid argument. Fifteenth argument must be greater than or equal to %d. Value: `%d`.', NL + NR + 1 + SQRE, LDVT ) );
	}
	if ( LDU2 < NL + NR + 1 ) {
		throw new RangeError( format( 'invalid argument. Nineteenth argument must be greater than or equal to %d. Value: `%d`.', NL + NR + 1, LDU2 ) );
	}
	if ( order === 'column-major' && ( LDVT2 < NL + NR + 1 + SQRE ) ) {
		throw new RangeError( format( 'invalid argument. Twenty-first argument must be greater than or equal to %d. Value: `%d`.', NL + NR + 1 + SQRE, LDVT2 ) );
	}
	if ( order === 'row-major' && ( LDVT2 < Math.max( 1, NL + NR + 1 ) ) ) {
		throw new RangeError( format( 'invalid argument. Twenty-first argument must be greater than or equal to max(1,%d). Value: `%d`.', NL + NR + 1, LDVT2 ) );
	}
	const od = stride2offset( NL + NR + 1, strideD );
	const oz = stride2offset( NL + NR + 1, strideZ );
	const odsigma = stride2offset( NL + NR + 1, strideDSIGMA );
	const oidxp = stride2offset( NL + NR + 1, strideIDXP );
	const oidx = stride2offset( NL + NR + 1, strideIDX );
	const oidxc = stride2offset( NL + NR + 1, strideIDXC );
	const oidxq = stride2offset( NL + NR + 1, strideIDXQ );
	const ocoltyp = stride2offset( NL + NR + 1, strideCOLTYP );
	if ( order === 'column-major' ) {
		su1 = 1;
		su2 = LDU;
		sv1 = 1;
		sv2 = LDVT;
		s21 = 1;
		s22 = LDU2;
		sv21 = 1;
		sv22 = LDVT2;
	} else {
		su1 = LDU;
		su2 = 1;
		sv1 = LDVT;
		sv2 = 1;
		s21 = LDU2;
		s22 = 1;
		sv21 = LDVT2;
		sv22 = 1;
	}
	return base( NL, NR, SQRE, K, D, strideD, od, Z, strideZ, oz, ALPHA, BETA, U, su1, su2, 0, VT, sv1, sv2, 0, DSIGMA, strideDSIGMA, odsigma, U2, s21, s22, 0, VT2, sv21, sv22, 0, IDXP, strideIDXP, oidxp, IDX, strideIDX, oidx, IDXC, strideIDXC, oidxc, IDXQ, strideIDXQ, oidxq, COLTYP, strideCOLTYP, ocoltyp );
}


// EXPORTS //

export default dlasd2;
