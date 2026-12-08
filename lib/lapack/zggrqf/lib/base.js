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

import zgerqf from '../../zgerqf/lib/base.js';
import zunmrq from '../../zunmrq/lib/base.js';
import zgeqrf from '../../zgeqrf/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const TSIZE = 4160; // T part of the zunmrq optimum, ( NBMAX + 1 ) * LDT, a reference PARAMETER


// FUNCTIONS //

/**
* Returns the optimal workspace length: the reference's LWKOPT, `max(M,P,N)*NB` (its workspace query), with each callee's optimum as the callee states it: zgerqf `M*NB`, zunmrq `P*NB + TSIZE`, zgeqrf `N*NB`.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {NonNegativeInteger} p - number of rows of `B`
* @param {NonNegativeInteger} N - number of columns of `A` and `B`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( M, p, N ) {
	const nb1 = ilaenv( 1, 'ZGERQF', ' ', M, N, -1, -1 );
	const nb2 = ilaenv( 1, 'ZGEQRF', ' ', p, N, -1, -1 );
	const nb3 = ilaenv( 1, 'ZUNMRQ', ' ', M, N, p, -1 );
	const nb = Math.max( nb1, nb2, nb3 );
	return Math.max( 1, Math.max( M, p, N ) * nb, ( p * nb ) + TSIZE );
}


// MAIN //

/**
* Computes a generalized RQ factorization of an M-by-N matrix A and a P-by-N matrix B: A = R·Q, B = Z·T·Q.
*
* ```text
* A = R*Q,        B = Z*T*Q,
* ```
*
* where Q is an N-by-N unitary matrix, Z is a P-by-P unitary matrix,
* and R and T are upper trapezoidal/triangular.
*
* A, TAUA, B, TAUB, and WORK are Complex128Arrays. Strides and offsets
* are in complex elements.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} p - number of rows of B
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {Complex128Array} A - M-by-N matrix (overwritten with R and reflectors)
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Complex128Array} TAUA - output: scalar factors of reflectors for Q
* @param {integer} strideTAUA - stride for `TAUA`
* @param {NonNegativeInteger} offsetTAUA - offset for `TAUA`
* @param {Complex128Array} B - P-by-N matrix (overwritten with T and reflectors)
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {Complex128Array} TAUB - output: scalar factors of reflectors for Z
* @param {integer} strideTAUB - stride for `TAUB`
* @param {NonNegativeInteger} offsetTAUB - offset for `TAUB`
* @param {Complex128Array} WORK - workspace of length at least `max(1,M,P,N)` (complex elements); for optimal performance at least `max( max(M,P,N)*NB, P*NB + TSIZE )` complex elements (`NB = 32` from `ilaenv`, `TSIZE = 4160`): the reference's `max(M,P,N)*NB` with the zunmrq optimum's T part, which enables the blocked paths; with less, the callees shrink their block size or go unblocked to fit
* @param {integer} strideWork - stride for `WORK`
* @param {NonNegativeInteger} offsetWork - offset for `WORK`
* @returns {integer} info - 0 on success
*/
function zggrqf( M, p, N, A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, B, strideB1, strideB2, offsetB, TAUB, strideTAUB, offsetTAUB, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	const min = Math.min;
	const max = Math.max;

	// No top-level quick return: the reference (zggrqf.f) always runs all three
	// sub-factorizations, each of which trivializes independently on its own zero
	// dimension. In particular the QR of B (zgeqrf(P,N,B)) is INDEPENDENT of M, so
	// it must still run (and set TAUB) when M === 0 but P,N > 0; likewise the RQ of
	// A must run when P === 0 but M,N > 0.

	// RQ factorization of M-by-N matrix A: A = R*Q
	zgerqf( M, N, A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, WORK, strideWork, offsetWork );

	// Update B := B*Q^H

	// The reflectors are in rows max(1,M-N+1):M of A (0-indexed: max(0,M-N) row)
	const offsetRQ = offsetA + ( max( 0, M - N ) * strideA1 );
	zunmrq( 'right', 'conjugate-transpose', p, N, min( M, N ), A, strideA1, strideA2, offsetRQ, TAUA, strideTAUA, offsetTAUA, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork ); // eslint-disable-line max-len

	// QR factorization of P-by-N matrix B: B = Z*T
	zgeqrf( p, N, B, strideB1, strideB2, offsetB, TAUB, strideTAUB, offsetTAUB, WORK, strideWork, offsetWork );

	return 0;
}


// EXPORTS //

export default zggrqf;
export { computeOptimalWorkSize };
