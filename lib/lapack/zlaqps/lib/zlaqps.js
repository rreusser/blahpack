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

import { isLayout, stride2offset, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Computes a step of QR factorization with column pivoting of a complex M-by-N matrix A by using Level 3 BLAS.
*
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {NonNegativeInteger} M - total rows of A
* @param {NonNegativeInteger} N - columns of current submatrix
* @param {integer} offset - rows already factored
* @param {NonNegativeInteger} nb - desired block size
* @param {Int32Array} kb - output (length-1 array): the number of columns actually factorized
* @param {Complex128Array} A - input matrix
* @param {PositiveInteger} LDA - leading dimension of `A`
* @param {Int32Array} JPVT - column permutation, 0-based, updated in place: `JPVT[i] = k` means column `k` of the full matrix `A` is in position `i` of `A*P`; columns swapped here have their entries swapped
* @param {integer} strideJPVT - `JPVT` stride length
* @param {Complex128Array} TAU - input array
* @param {integer} strideTAU - `TAU` stride length
* @param {Float64Array} VN1 - input array
* @param {integer} strideVN1 - `VN1` stride length
* @param {Float64Array} VN2 - input array
* @param {integer} strideVN2 - `VN2` stride length
* @param {Complex128Array} AUXV - input array
* @param {integer} strideAUXV - `AUXV` stride length
* @param {Complex128Array} F - input matrix
* @param {PositiveInteger} LDF - leading dimension of `F`
* @throws {TypeError} first argument must be a valid order
* @returns {Complex128Array} `F`
*/
function zlaqps( order, M, N, offset, nb, kb, A, LDA, JPVT, strideJPVT, TAU, strideTAU, VN1, strideVN1, VN2, strideVN2, AUXV, strideAUXV, F, LDF ) {
	let sa1, sa2, sf1, sf2;

	if ( !isLayout( order ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid order. Value: `%s`.', order ) );
	}
	if ( M < 0 ) {
		throw new RangeError( format( 'invalid argument. Second argument must be a nonnegative integer. Value: `%d`.', M ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( order === 'row-major' && LDF < Math.max( 1, nb ) ) {
		throw new RangeError( format( 'invalid argument. Twentieth argument must be greater than or equal to max(1,nb). Value: `%d`.', LDF ) );
	}
	if ( order === 'column-major' && LDF < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Twentieth argument must be greater than or equal to max(1,N). Value: `%d`.', LDF ) );
	}
	if ( order === 'row-major' && LDA < Math.max( 1, N ) ) {
		throw new RangeError( format( 'invalid argument. Eighth argument must be greater than or equal to max(1,N). Value: `%d`.', LDA ) );
	}
	if ( order === 'column-major' && LDA < Math.max( 1, M ) ) {
		throw new RangeError( format( 'invalid argument. Eighth argument must be greater than or equal to max(1,M). Value: `%d`.', LDA ) );
	}
	if ( order === 'column-major' ) {
		sa1 = 1;
		sa2 = LDA;
		sf1 = 1;
		sf2 = LDF;
	} else {
		sa1 = LDA;
		sa2 = 1;
		sf1 = LDF;
		sf2 = 1;
	}
	const oj = stride2offset( N, strideJPVT );
	const ot = stride2offset( nb, strideTAU );
	const ovn1 = stride2offset( N, strideVN1 );
	const ovn2 = stride2offset( N, strideVN2 );
	const oa = stride2offset( nb, strideAUXV );
	return base( M, N, offset, nb, kb, A, sa1, sa2, 0, JPVT, strideJPVT, oj, TAU, strideTAU, ot, VN1, strideVN1, ovn1, VN2, strideVN2, ovn2, AUXV, strideAUXV, oa, F, sf1, sf2, 0 );
}


// EXPORTS //

export default zlaqps;
