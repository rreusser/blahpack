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
import strided from './strided.js';
import workspace from './workspace.js';


// MAIN //

/**
* Uses inverse iteration to find right and/or left eigenvectors of a complex upper Hessenberg matrix.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {('left'|'right'|'both')} side - specifies the operation type
* @param {('qr'|'no-source')} eigsrc - specifies the operation type
* @param {('no-init'|'user')} initv - specifies the operation type
* @param {Uint8Array} SELECT - input array
* @param {integer} strideSELECT - stride length for `SELECT`
* @param {NonNegativeInteger} N - number of columns
* @param {Complex128Array} H - input matrix
* @param {PositiveInteger} LDH - leading dimension of `H`
* @param {Complex128Array} w - input array
* @param {integer} strideW - stride length for `w`
* @param {Complex128Array} VL - input matrix
* @param {PositiveInteger} LDVL - leading dimension of `VL`
* @param {Complex128Array} VR - input matrix
* @param {PositiveInteger} LDVR - leading dimension of `VR`
* @param {NonNegativeInteger} mm - the number of columns in the arrays VL and/or VR.
* @param {Int32Array} M - input/output (length-1 array): number of rows
* @param {(Complex128Array|null)} WORK - input array
* @param {(Float64Array|null)} RWORK - input array
* @param {Int32Array} IFAILL - on exit, if side is 'left' or 'both': for each column i of `VL` holding a computed left eigenvector (0 <= i < M), the 0-based index k of the eigenvalue w[k] whose left eigenvector failed to converge, or -1 where it converged (the reference stores the 1-based index, with 0 for converged); entries M..mm-1 are not written, and IFAILL is not referenced if side is 'right' (length mm)
* @param {integer} strideIFAILL - stride length for `IFAILL`
* @param {Int32Array} IFAILR - on exit, if side is 'right' or 'both': for each column i of `VR` holding a computed right eigenvector (0 <= i < M), the 0-based index k of the eigenvalue w[k] whose right eigenvector failed to converge, or -1 where it converged (the reference stores the 1-based index, with 0 for converged); entries M..mm-1 are not written, and IFAILR is not referenced if side is 'left' (length mm)
* @param {integer} strideIFAILR - stride length for `IFAILR`
* @throws {TypeError} first argument must be a valid order
* @throws {TypeError} second argument must be one of the following: "both", "left", "right"
* @throws {TypeError} third argument must be one of the following: "no-source", "qr"
* @throws {TypeError} fourth argument must be one of the following: "no-init", "user"
* @throws {RangeError} seventh argument must be a nonnegative integer
* @throws {RangeError} ninth argument must be greater than or equal to `max( 1, N )`
* @throws {RangeError} thirteenth argument is invalid (column-major: rejected when `LDVL < 1 || ( ( side === "left" || side === "both" ) && LDVL < N )`)
* @throws {RangeError} thirteenth argument is invalid (row-major: rejected when `LDVL < 1 || ( ( side === "left" || side === "both" ) && LDVL < max( 1, mm ) )`)
* @throws {RangeError} fifteenth argument is invalid (column-major: rejected when `LDVR < 1 || ( ( side === "right" || side === "both" ) && LDVR < N )`)
* @throws {RangeError} fifteenth argument is invalid (row-major: rejected when `LDVR < 1 || ( ( side === "right" || side === "both" ) && LDVR < max( 1, mm ) )`)
* @returns {integer} status code (0 = success)
*/
function zhsein( order, side, eigsrc, initv, SELECT, strideSELECT, N, H, LDH, w, strideW, VL, LDVL, VR, LDVR, mm, M, WORK, RWORK, IFAILL, strideIFAILL, IFAILR, strideIFAILR ) { // eslint-disable-line max-len, max-params
	let sh1, sh2, svl1, svl2, svr1, svr2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( side !== 'both' && side !== 'left' && side !== 'right' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "both", "left", "right". Value: `%s`.', side ) );
	}
	if ( eigsrc !== 'no-source' && eigsrc !== 'qr' ) {
		throw new TypeError( format( 'invalid argument. Third argument must be one of the following: "no-source", "qr". Value: `%s`.', eigsrc ) );
	}
	if ( initv !== 'no-init' && initv !== 'user' ) {
		throw new TypeError( format( 'invalid argument. Fourth argument must be one of the following: "no-init", "user". Value: `%s`.', initv ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Seventh argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( LDH < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Ninth argument must be greater than or equal to max(1,%d). Value: `%d`.', N, LDH ) );
	}
	if ( order === 'column-major' && ( LDVL < 1 || ( ( side === 'left' || side === 'both' ) && LDVL < N ) ) ) {
		throw new RangeError( format( 'invalid argument. Thirteenth argument is invalid (column-major: rejected when `LDVL < 1 || ( ( side === "left" || side === "both" ) && LDVL < N )`). Value: `%d`.', LDVL ) );
	}
	if ( order === 'row-major' && ( LDVL < 1 || ( ( side === 'left' || side === 'both' ) && LDVL < Math.max( 1, mm ) ) ) ) {
		throw new RangeError( format( 'invalid argument. Thirteenth argument is invalid (row-major: rejected when `LDVL < 1 || ( ( side === "left" || side === "both" ) && LDVL < max( 1, mm ) )`). Value: `%d`.', LDVL ) );
	}
	if ( order === 'column-major' && ( LDVR < 1 || ( ( side === 'right' || side === 'both' ) && LDVR < N ) ) ) {
		throw new RangeError( format( 'invalid argument. Fifteenth argument is invalid (column-major: rejected when `LDVR < 1 || ( ( side === "right" || side === "both" ) && LDVR < N )`). Value: `%d`.', LDVR ) );
	}
	if ( order === 'row-major' && ( LDVR < 1 || ( ( side === 'right' || side === 'both' ) && LDVR < Math.max( 1, mm ) ) ) ) {
		throw new RangeError( format( 'invalid argument. Fifteenth argument is invalid (row-major: rejected when `LDVR < 1 || ( ( side === "right" || side === "both" ) && LDVR < max( 1, mm ) )`). Value: `%d`.', LDVR ) );
	}
	const offsetIFAILL = stride2offset( mm, strideIFAILL );
	const offsetIFAILR = stride2offset( mm, strideIFAILR );
	if ( order === 'column-major' ) {
		sh1 = 1;
		sh2 = LDH;
		svl1 = 1;
		svl2 = LDVL;
		svr1 = 1;
		svr2 = LDVR;
	} else {
		sh1 = LDH;
		sh2 = 1;
		svl1 = LDVL;
		svl2 = 1;
		svr1 = LDVR;
		svr2 = 1;
	}
	( { WORK, RWORK } = workspace( N, WORK, RWORK ) );
	return strided( side, eigsrc, initv, SELECT, strideSELECT, 0, N, H, sh1, sh2, 0, w, strideW, 0, VL, svl1, svl2, 0, VR, svr1, svr2, 0, mm, M, WORK, 1, 0, RWORK, 1, 0, IFAILL, strideIFAILL, offsetIFAILL, IFAILR, strideIFAILR, offsetIFAILR ); // eslint-disable-line max-len
}


// EXPORTS //

export default zhsein;
