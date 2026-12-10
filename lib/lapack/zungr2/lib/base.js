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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlacgv from '../../zlacgv/lib/base.js';
import zlarf1l from '../../zlarf1l/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';


// VARIABLES //

// conj( TAU(i) ) for ZLARF1L, filled before each call
const CONJ_TAU = new Complex128Array( 1 );
const CONJ_TAUv = reinterpret( CONJ_TAU, 0 );

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const NEG_TAU = { 're': 0.0, 'im': 0.0 }; // negTau


// MAIN //

/**
* Generates all or part of the unitary matrix Q from an RQ factorization determined by zgerqf (unblocked algorithm).
*
* ```text
* Q = H(1)^H * H(2)^H * ... * H(K)^H
* ```
*
* as returned by ZGERQF.
*
* ## Notes
*
* -   On entry, the (M-K+i)-th row of A must contain the vector which defines
*     the elementary reflector H(i), for i = 1, 2, ..., K, as returned by
*     ZGERQF in the last K rows of its array argument A.
*
* -   On exit, A contains the M-by-N matrix Q.
*
* @private
* @param {NonNegativeInteger} M - number of rows of Q (0 <= M <= N)
* @param {NonNegativeInteger} N - number of columns of Q (N >= M)
* @param {NonNegativeInteger} K - number of elementary reflectors (0 <= K <= M)
* @param {Complex128Array} A - input/output matrix (M x N)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} TAU - scalar factors of reflectors (length K)
* @param {integer} strideTAU - stride for TAU (complex elements)
* @param {NonNegativeInteger} offsetTAU - starting index for TAU (complex elements)
* @param {Complex128Array} WORK - workspace (length >= M)
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @returns {integer} status code (0 = success)
*/
function zungr2( M, N, K, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let ia, it, ii, i, j, l;

	/* @complex-arrays A, TAU, WORK */

	if ( M <= 0 ) {
		return 0;
	}

	const Av = reinterpret( A, 0 );
	const tauv = reinterpret( TAU, 0 );

	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;
	const st = strideTAU * 2;

	// Initialize rows 0..M-K-1 to rows of the unit matrix

	// Fortran: IF (K < M) THEN DO 20 J=1,N; DO 10 L=1,M-K; A(L,J)=ZERO

	//          IF (J > N-M .AND. J <= N-K) A(M-N+J, J) = ONE
	if ( K < M ) {
		for ( j = 0; j < N; j++ ) {
			for ( l = 0; l < M - K; l++ ) {
				ia = oA + ( l * sa1 ) + ( j * sa2 );
				Av[ ia ] = 0.0;
				Av[ ia + 1 ] = 0.0;
			}
			// Fortran 1-based: J > N-M AND J <= N-K => 0-based: j >= N-M AND j < N-K
			if ( j >= N - M && j < N - K ) {
				// Fortran: A(M-N+J, J) = ONE; 0-based row M-N+j, with J = j + 1
				ia = oA + ( ( M - N + j ) * sa1 ) + ( j * sa2 );
				Av[ ia ] = 1.0;
				Av[ ia + 1 ] = 0.0;
			}
		}
	}

	// Apply each reflector: i = 1..K (1-based), JS: i = 0..K-1
	// Fortran: II = M - K + I (1-based row index of current reflector)
	// JS: ii = M - K + i (0-based)
	for ( i = 0; i < K; i++ ) {
		ii = M - K + i;
		it = ( offsetTAU * 2 ) + ( i * st );

		// Fortran: ZLACGV(N-M+II-1, A(II,1), LDA); count N-M+II-1 = N-M+ii, with II = ii + 1
		zlacgv( N - M + ii, A, strideA2, offsetA + ( ii * strideA1 ) );

		// ZLARF1L('Right', II-1, N-M+II, A(II,1), LDA, CONJG(TAU(I)), A, LDA, WORK); v(N-M+II) = 1 is implicit

		// II-1 = ii rows and N-M+II = N-M+ii+1 columns of C = A(1,1), with II = ii + 1;
		// V is row ii of A (stride strideA2). With ii = 0 the call is a no-op and is skipped.
		if ( ii > 0 ) {
			CONJ_TAUv[ 0 ] = tauv[ it ];
			CONJ_TAUv[ 1 ] = -tauv[ it + 1 ];
			zlarf1l('right', ii, N - M + ii + 1, A, strideA2, offsetA + ( ii * strideA1 ), CONJ_TAU, 0, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork);
		}

		// ZSCAL(N-M+II-1, -TAU(I), A(II,1), LDA)
		// Fortran: N-M+II-1 elements, II 1-based = N-M+(ii+1)-1 = N-M+ii
		// Starts at A(II,1), stride LDA = strideA2
		NEG_TAU.re = -tauv[ it ];
		NEG_TAU.im = -tauv[ it + 1 ];
		zscal(N - M + ii, NEG_TAU, A, strideA2, offsetA + ( ii * strideA1 ));

		// Conjugate back
		zlacgv( N - M + ii, A, strideA2, offsetA + ( ii * strideA1 ) );

		// A(II, N-M+II) = ONE - DCONJG(TAU(I))
		ia = oA + ( ii * sa1 ) + ( ( N - M + ii ) * sa2 );
		Av[ ia ] = 1.0 - tauv[ it ];
		Av[ ia + 1 ] = 0.0 + tauv[ it + 1 ]; // 0 - ( -tau_i ): ONE is complex, so its +0 imaginary part is kept (ticket 0152)

		// Zero out columns N-M+ii+1..N-1 of row ii

		// Fortran: DO 30 L = N-M+II+1, N; A(II,L) = ZERO

		// 0-based: l from N-M+ii+1 to N-1
		for ( l = N - M + ii + 1; l < N; l++ ) {
			ia = oA + ( ii * sa1 ) + ( l * sa2 );
			Av[ ia ] = 0.0;
			Av[ ia + 1 ] = 0.0;
		}
	}
	return 0;
}


// EXPORTS //

export default zungr2;
