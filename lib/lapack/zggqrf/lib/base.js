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

import zgeqrf from '../../zgeqrf/lib/base.js';
import zunmqr from '../../zunmqr/lib/base.js';
import zgerqf from '../../zgerqf/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const TSIZE = 4160; // T part of the zunmqr optimum, ( NBMAX + 1 ) * LDT, a reference PARAMETER


// FUNCTIONS //

/**
* Returns the optimal workspace length: the reference's LWKOPT, `max(N,M,P)*NB` (its workspace query), with each callee's optimum as the callee states it: zgeqrf `M*NB`, zunmqr `P*NB + TSIZE`, zgerqf `N*NB`.
*
* @private
* @param {NonNegativeInteger} N - number of rows of `A` and `B`
* @param {NonNegativeInteger} M - number of columns of `A`
* @param {NonNegativeInteger} p - number of columns of `B`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( N, M, p ) {
	const nb1 = ilaenv( 1, 'ZGEQRF', ' ', N, M, -1, -1 );
	const nb2 = ilaenv( 1, 'ZGERQF', ' ', N, p, -1, -1 );
	const nb3 = ilaenv( 1, 'ZUNMQR', ' ', N, M, p, -1 );
	const nb = Math.max( nb1, nb2, nb3 );
	return Math.max( 1, Math.max( N, M, p ) * nb, ( p * nb ) + TSIZE );
}


// MAIN //

/**
* Computes a generalized QR factorization of an N-by-M matrix A and an N-by-P matrix B: A = Q·R, B = Q·T·Z.
*
* ```text
* A = Q*R,        B = Q*T*Z,
* ```
*
* where Q is an N-by-N unitary matrix, Z is a P-by-P unitary matrix,
* and R and T are upper trapezoidal/triangular.
*
* A, TAUA, B, TAUB, and WORK are Complex128Arrays. Strides and offsets
* are in complex elements.
*
* @private
* @param {NonNegativeInteger} N - number of rows of A and B
* @param {NonNegativeInteger} M - number of columns of A
* @param {NonNegativeInteger} p - number of columns of B
* @param {Complex128Array} A - N-by-M matrix (overwritten with R and reflectors)
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Complex128Array} TAUA - output: scalar factors of reflectors for Q
* @param {integer} strideTAUA - stride for `TAUA`
* @param {NonNegativeInteger} offsetTAUA - offset for `TAUA`
* @param {Complex128Array} B - N-by-P matrix (overwritten with T and reflectors)
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Complex128Array} TAUB - output: scalar factors of reflectors for Z
* @param {integer} strideTAUB - stride for `TAUB`
* @param {NonNegativeInteger} offsetTAUB - offset for `TAUB`
* @param {Complex128Array} WORK - workspace of length at least `max(1,N,M,P)` (complex elements); for optimal performance at least `max( max(N,M,P)*NB, P*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`), the reference's `max(N,M,P)*NB` with the zunmqr optimum's T part, which enables the blocked paths; the callees shrink their block size to fit a shorter one
* @param {integer} strideWork - stride for `WORK`
* @param {NonNegativeInteger} offsetWork - offset for `WORK`
* @returns {integer} info - 0 on success
*/
function zggqrf( N, M, p, A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, B, strideB1, strideB2, offsetB, TAUB, strideTAUB, offsetTAUB, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	const min = Math.min;

	// Quick return if possible
	if ( N === 0 ) {
		return 0;
	}

	// QR factorization of N-by-M matrix A: A = Q*R
	zgeqrf( N, M, A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, WORK, strideWork, offsetWork );

	// Update B := Q^H * B
	zunmqr( 'left', 'conjugate-transpose', N, p, min( N, M ), A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork ); // eslint-disable-line max-len

	// RQ factorization of N-by-P matrix B: B = T*Z
	zgerqf( N, p, B, strideB1, strideB2, offsetB, TAUB, strideTAUB, offsetTAUB, WORK, strideWork, offsetWork );

	return 0;
}


// EXPORTS //

export default zggqrf;
export { computeOptimalWorkSize };
