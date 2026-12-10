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

import { reinterpret } from '../../../util.js';
import zlarf1l from '../../zlarf1l/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const NEG_TAU = { 're': 0.0, 'im': 0.0 }; // negTau


// MAIN //

/**
* Generates all or part of the unitary matrix Q from a QL factorization determined by zgeqlf (unblocked algorithm).
*
* Q = H(K) ... H(2) H(1)
*
* as returned by ZGEQLF (QL factorization, unblocked algorithm).
*
* ## Notes
*
* -   On entry, the (N-K+i)-th column of A must contain the vector which
* defines the elementary reflector H(i), for i = 1, 2, ..., K, as
* returned by ZGEQLF in the last K columns of its array argument A.
*
* -   On exit, A contains the M-by-N matrix Q.
*
* @private
* @param {NonNegativeInteger} M - number of rows of Q (M >= 0)
* @param {NonNegativeInteger} N - number of columns of Q (0 <= N <= M)
* @param {NonNegativeInteger} K - number of elementary reflectors (0 <= K <= N)
* @param {Complex128Array} A - input/output matrix (M x N)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} TAU - scalar factors of reflectors (length K)
* @param {integer} strideTAU - stride for TAU (complex elements)
* @param {NonNegativeInteger} offsetTAU - starting index for TAU (complex elements)
* @param {Complex128Array} WORK - workspace (length >= N)
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @returns {integer} status code (0 = success)
*/
function zung2l( M, N, K, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	let ia, it, ii, i, j, l;

	/* @complex-arrays A, TAU, WORK */

	if ( N <= 0 ) {
		return 0;
	}

	const Av = reinterpret( A, 0 );
	const tauv = reinterpret( TAU, 0 );

	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	const st = strideTAU * 2;

	// Initialize columns 0..N-K-1 to columns of the unit matrix.

	// Fortran: DO 20 J = 1, N-K; set A(M-N+J, J) = ONE, rest = ZERO
	for ( j = 0; j < N - K; j++ ) {
		for ( l = 0; l < M; l++ ) {
			ia = oA + (l * sa1) + (j * sa2);
			Av[ ia ] = 0.0;
			Av[ ia + 1 ] = 0.0;
		}
		// Diagonal element at row M-N+j
		ia = oA + (( M - N + j ) * sa1) + (j * sa2);
		Av[ ia ] = 1.0;
		Av[ ia + 1 ] = 0.0;
	}

	// Apply each reflector in forward order: i = 0, 1, ..., K-1
	// Fortran: DO 40 I = 1, K (1-based)
	for ( i = 0; i < K; i++ ) {
		// ii = N-K+i (0-based column index)
		ii = N - K + i;
		it = (offsetTAU * 2) + (i * st);

		// Set A(M-N+ii, ii) = 1 before applying the reflector
		ia = oA + (( M - N + ii ) * sa1) + (ii * sa2);
		Av[ ia ] = 1.0;
		Av[ ia + 1 ] = 0.0;

		// Apply H(i) to A(0:M-N+ii, 0:ii-1) from the left

		// Fortran: ZLARF1L('Left', M-N+II, II-1, A(1,II), 1, TAU(I), A, LDA, WORK)

		// M-N+II (1-based count) = M-N+ii+1 (0-based rows: 0..M-N+ii)

		// II-1 (1-based count) = ii (0-based cols: 0..ii-1)
		if ( ii > 0 ) {
			zlarf1l(
				'left', M - N + ii + 1, ii,
				A, strideA1, offsetA + (ii * strideA2),
				TAU, offsetTAU + (i * strideTAU),
				A, strideA1, strideA2, offsetA,
				WORK, strideWork, offsetWork
			);
		}

		// Scale the reflector column above the diagonal: ZSCAL(M-N+II-1, -TAU(I), A(1,II), 1)
		// M-N+II-1 (1-based count) = M-N+ii (0-based: M-N+ii elements from row 0)
		if ( M - N + ii > 0 ) {
			NEG_TAU.re = -tauv[ it ];
			NEG_TAU.im = -tauv[ it + 1 ];
			zscal(
				M - N + ii, NEG_TAU,
				A, strideA1, offsetA + (ii * strideA2)
			);
		}

		// A(M-N+ii, ii) = 1 - TAU(i)  (complex: (1,0) - tau)
		ia = oA + (( M - N + ii ) * sa1) + (ii * sa2);
		Av[ ia ] = 1.0 - tauv[ it ];
		Av[ ia + 1 ] = 0.0 - tauv[ it + 1 ]; // ONE is complex: gfortran keeps its +0 imaginary part (ticket 0152)

		// Zero out rows M-N+ii+1 to M-1 of column ii

		// Fortran: DO 30 L = M-N+II+1, M
		for ( l = M - N + ii + 1; l < M; l++ ) {
			ia = oA + (l * sa1) + (ii * sa2);
			Av[ ia ] = 0.0;
			Av[ ia + 1 ] = 0.0;
		}
	}
	return 0;
}


// EXPORTS //

export default zung2l;
