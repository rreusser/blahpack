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

import dgerqf from '../../dgerqf/lib/base.js';
import dormrq from '../../dormrq/lib/base.js';
import dgeqrf from '../../dgeqrf/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const TSIZE = 4160; // T part of the dormrq optimum, ( NBMAX + 1 ) * LDT, a reference PARAMETER


// FUNCTIONS //

/**
* Returns the optimal workspace length: the reference's LWKOPT, `max(M,P,N)*NB` (its workspace query), with each callee's optimum as the callee states it: dgerqf `M*NB`, dormrq `P*NB + TSIZE`, dgeqrf `N*NB`.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {NonNegativeInteger} p - number of rows of `B`
* @param {NonNegativeInteger} N - number of columns of `A` and `B`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( M, p, N ) {
	const nb1 = ilaenv( 1, 'DGERQF', ' ', M, N, -1, -1 );
	const nb2 = ilaenv( 1, 'DGEQRF', ' ', p, N, -1, -1 );
	const nb3 = ilaenv( 1, 'DORMRQ', ' ', M, N, p, -1 );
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
* where Q is an N-by-N orthogonal matrix, Z is a P-by-P orthogonal matrix,
* and R and T are upper trapezoidal/triangular.
*
* The caller must supply `work` as a `Float64Array` of length at least
* `max(1, M, p, N)` elements. For optimum performance (blocked paths in
* `dgerqf`, `dormrq`, and `dgeqrf`), the length should be
* `max( max(M,P,N)*NB, P*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`): the reference's `max(M,P,N)*NB` with the dormrq optimum's T part, which enables the blocked paths.
* With less, the callees shrink their block size or go unblocked to fit.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} p - number of rows of B
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {Float64Array} A - M-by-N matrix (overwritten with R and reflectors)
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} TAUA - output: scalar factors of reflectors for Q
* @param {integer} strideTAUA - stride for TAUA
* @param {NonNegativeInteger} offsetTAUA - offset for TAUA
* @param {Float64Array} B - P-by-N matrix (overwritten with T and reflectors)
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} TAUB - output: scalar factors of reflectors for Z
* @param {integer} strideTAUB - stride for TAUB
* @param {NonNegativeInteger} offsetTAUB - offset for TAUB
* @param {Float64Array} work - workspace of length at least `max(1,M,P,N)`; for optimal performance at least `max( max(M,P,N)*NB, P*NB + TSIZE )` (`NB = 32` from `ilaenv`, `TSIZE = 4160`): the reference's `max(M,P,N)*NB` with the dormrq optimum's T part, which enables the blocked paths
* @param {integer} strideWork - stride for work
* @param {NonNegativeInteger} offsetWork - starting index for work
* @returns {integer} info - 0 on success
*/
function dggrqf( M, p, N, A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, B, strideB1, strideB2, offsetB, TAUB, strideTAUB, offsetTAUB, work, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params

	// No top-level quick return: the reference (dggrqf.f) always runs all three
	// sub-factorizations, each of which trivializes independently on its own zero
	// dimension. In particular the QR of B (dgeqrf(P,N,B)) is INDEPENDENT of M, so
	// it must still run (and set TAUB) when M === 0 but P,N > 0; likewise the RQ of
	// A must run when P === 0 but M,N > 0.

	// RQ factorization of M-by-N matrix A: A = R*Q
	dgerqf( M, N, A, strideA1, strideA2, offsetA, TAUA, strideTAUA, offsetTAUA, work, strideWork, offsetWork );

	// Update B := B*Q**T
	const k = Math.min( M, N );

	// Offset to A(max(1,M-N+1), 1) in 0-based: row max(0, M-N)
	const offsetAQ = offsetA + ( Math.max( 0, M - N ) * strideA1 );
	dormrq( 'right', 'transpose', p, N, k, A, strideA1, strideA2, offsetAQ, TAUA, strideTAUA, offsetTAUA, B, strideB1, strideB2, offsetB, work, strideWork, offsetWork ); // eslint-disable-line max-len

	// QR factorization of P-by-N matrix B: B = Z*T
	dgeqrf( p, N, B, strideB1, strideB2, offsetB, TAUB, strideTAUB, offsetTAUB, work, strideWork, offsetWork );

	return 0;
}


// EXPORTS //

export default dggrqf;
export { computeOptimalWorkSize };
