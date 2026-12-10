/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import dlartg from '../../dlartg/lib/base.js';
import zlags2 from '../../zlags2/lib/base.js';
import zlapll from '../../zlapll/lib/base.js';
import zlaset from '../../zlaset/lib/base.js';
import zrot from '../../zrot/lib/base.js';
import { maxnum, minnum, reinterpret } from '../../../util.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const B2 = { 're': 0.0, 'im': 0.0 }; // b2
const A2 = { 're': 0.0, 'im': 0.0 }; // a2 when it is not CZERO

const MAXIT = 40;
const ZERO = 0.0;
const ONE = 1.0;
const HUGENUM = 1.7976931348623157e+308;
const CZERO = new Complex128( 0.0, 0.0 );
const CONE = new Complex128( 1.0, 0.0 );
const ssminArr = new Float64Array( 1 );

// Scratch arrays for passing complex sines to zrot:
const snuArr = new Float64Array( 2 );
const snvArr = new Float64Array( 2 );
const snqArr = new Float64Array( 2 );
const conjSnuArr = new Float64Array( 2 );
const conjSnvArr = new Float64Array( 2 );

const snu = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const snv = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const snq = new Complex128Array( 1 ); // scratch, zeroed where it was allocated

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const CSU = new Float64Array( 1 );
const CSV = new Float64Array( 1 );
const CSQ = new Float64Array( 1 );
const C_ZTGSJA = new Float64Array( 1 );
const S_ZTGSJA = new Float64Array( 1 );
const R_ZTGSJA = new Float64Array( 1 );


// MAIN //

/**
* Computes the generalized singular value decomposition (GSVD) of two complex
* upper triangular (or trapezoidal) matrices A and B.
*
* On entry, it is assumed that matrices A and B have the forms obtained by
* the preprocessing subroutine ZGGSVP.
*
* On exit, Uᴴ·A·Q = D1·(0 R), Vᴴ·B·Q = D2·(0 R), where U, V and Q are
* unitary matrices.
*
* @private
* @param {('update'|'initialize'|'none')} jobu - `'update'`, `'initialize'`, or `'none'`
* @param {('update'|'initialize'|'none')} jobv - `'update'`, `'initialize'`, or `'none'`
* @param {('update'|'initialize'|'none')} jobq - `'update'`, `'initialize'`, or `'none'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} p - number of rows of B
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {integer} K - dimension of the first block
* @param {integer} l - dimension of the second block
* @param {Complex128Array} A - M-by-N matrix A (overwritten)
* @param {integer} strideA1 - stride of first dimension of A (complex elements)
* @param {integer} strideA2 - stride of second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} B - P-by-N matrix B (overwritten)
* @param {integer} strideB1 - stride of first dimension of B (complex elements)
* @param {integer} strideB2 - stride of second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (complex elements)
* @param {number} tola - convergence tolerance for A
* @param {number} tolb - convergence tolerance for B
* @param {Float64Array} ALPHA - output array for generalized singular values (length N)
* @param {integer} strideALPHA - stride for ALPHA
* @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA
* @param {Float64Array} BETA - output array for generalized singular values (length N)
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {Complex128Array} U - M-by-M unitary matrix U
* @param {integer} strideU1 - stride of first dimension of U (complex elements)
* @param {integer} strideU2 - stride of second dimension of U (complex elements)
* @param {NonNegativeInteger} offsetU - starting index for U (complex elements)
* @param {Complex128Array} V - P-by-P unitary matrix V
* @param {integer} strideV1 - stride of first dimension of V (complex elements)
* @param {integer} strideV2 - stride of second dimension of V (complex elements)
* @param {NonNegativeInteger} offsetV - starting index for V (complex elements)
* @param {Complex128Array} Q - N-by-N unitary matrix Q
* @param {integer} strideQ1 - stride of first dimension of Q (complex elements)
* @param {integer} strideQ2 - stride of second dimension of Q (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
* @param {Complex128Array} WORK - workspace array of length 2*N
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Int32Array} ncycle - output: ncycle[0] receives the number of cycles
* @returns {integer} info - 0 for success, 1 if not converged
*/
function ztgsja( jobu, jobv, jobq, M, p, N, K, l, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, tola, tolb, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, WORK, strideWork, offsetWork, ncycle ) {
	const csu = CSU;
	const snuv = reinterpret( snu, 0 );
	snuv.fill( 0.0 );
	const csv = CSV;
	const snvv = reinterpret( snv, 0 );
	snvv.fill( 0.0 );
	const csq = CSQ;
	const snqv = reinterpret( snq, 0 );
	snqv.fill( 0.0 );
	const c = C_ZTGSJA;
	const s = S_ZTGSJA;
	const r = R_ZTGSJA;
	let kcycle, upper, error, gamma, info, a1, a2, a3, b1, b3, ia, ib;
	let i, j;

	// Decode and test the input parameters
	const initu = ( jobu === 'initialize' );
	const wantu = initu || ( jobu === 'update' );

	const initv = ( jobv === 'initialize' );
	const wantv = initv || ( jobv === 'update' );

	const initq = ( jobq === 'initialize' );
	const wantq = initq || ( jobq === 'update' );

	info = 0;

	// Get Float64 views and convert complex strides/offsets to Float64 indices
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;

	// Initialize U, V and Q, if necessary
	if ( initu ) {
		zlaset( 'all', M, M, CZERO, CONE, U, strideU1, strideU2, offsetU );
	}
	if ( initv ) {
		zlaset( 'all', p, p, CZERO, CONE, V, strideV1, strideV2, offsetV );
	}
	if ( initq ) {
		zlaset( 'all', N, N, CZERO, CONE, Q, strideQ1, strideQ2, offsetQ );
	}

	// Loop until convergence
	upper = false;
	for ( kcycle = 1; kcycle <= MAXIT; kcycle++ ) {
		upper = !upper;

		for ( i = 0; i < l - 1; i++ ) {
			for ( j = i + 1; j < l; j++ ) {
				a1 = ZERO;
				a2 = CZERO;
				a3 = ZERO;

				// A1 = DBLE( A( K+I, N-L+I ) ) — real part of diagonal
				if ( K + i < M ) {
					ia = oA + ( ( K + i ) * sa1 ) + ( ( N - l + i ) * sa2 );
					a1 = Av[ ia ]; // real part only
				}
				// A3 = DBLE( A( K+J, N-L+J ) )
				if ( K + j < M ) {
					ia = oA + ( ( K + j ) * sa1 ) + ( ( N - l + j ) * sa2 );
					a3 = Av[ ia ]; // real part only
				}

				// B1 = DBLE( B( I, N-L+I ) )
				ib = oB + ( i * sb1 ) + ( ( N - l + i ) * sb2 );
				b1 = Bv[ ib ]; // real part only

				// B3 = DBLE( B( J, N-L+J ) )
				ib = oB + ( j * sb1 ) + ( ( N - l + j ) * sb2 );
				b3 = Bv[ ib ]; // real part only

				if ( upper ) {
					// A2 = A( K+I, N-L+J ) — complex
					if ( K + i < M ) {
						ia = oA + ( ( K + i ) * sa1 ) + ( ( N - l + j ) * sa2 );
						A2.re = Av[ ia ];
						A2.im = Av[ ia + 1 ];
						a2 = A2;
					}
					// B2 = B( I, N-L+J ) — complex
					ib = oB + ( i * sb1 ) + ( ( N - l + j ) * sb2 );
					B2.re = Bv[ ib ];
					B2.im = Bv[ ib + 1 ];
				} else {
					// A2 = A( K+J, N-L+I ) — complex
					if ( K + j < M ) {
						ia = oA + ( ( K + j ) * sa1 ) + ( ( N - l + i ) * sa2 );
						A2.re = Av[ ia ];
						A2.im = Av[ ia + 1 ];
						a2 = A2;
					}
					// B2 = B( J, N-L+I ) — complex
					ib = oB + ( j * sb1 ) + ( ( N - l + i ) * sb2 );
					B2.re = Bv[ ib ];
					B2.im = Bv[ ib + 1 ];
				}

				zlags2( upper, a1, a2, a3, b1, B2, b3, csu, snu, 0, csv, snv, 0, csq, snq, 0 );

				// Pack complex sines into Float64Array[2] for zrot
				snuArr[ 0 ] = snuv[ 0 ];
				snuArr[ 1 ] = snuv[ 1 ];
				snvArr[ 0 ] = snvv[ 0 ];
				snvArr[ 1 ] = snvv[ 1 ];
				snqArr[ 0 ] = snqv[ 0 ];
				snqArr[ 1 ] = snqv[ 1 ];

				// DCONJG(SNU) for row rotation of A
				conjSnuArr[ 0 ] = snuv[ 0 ];
				conjSnuArr[ 1 ] = -snuv[ 1 ];

				// DCONJG(SNV) for row rotation of B
				conjSnvArr[ 0 ] = snvv[ 0 ];
				conjSnvArr[ 1 ] = -snvv[ 1 ];

				// Update (K+I)-th and (K+J)-th rows of matrix A: U^H * A
				if ( K + j < M ) {
					zrot( l, A, strideA2, offsetA + ( ( K + j ) * strideA1 ) + ( ( N - l ) * strideA2 ), A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l ) * strideA2 ), csu[ 0 ], conjSnuArr );
				}

				// Update I-th and J-th rows of matrix B: V^H * B
				zrot( l, B, strideB2, offsetB + ( j * strideB1 ) + ( ( N - l ) * strideB2 ), B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l ) * strideB2 ), csv[ 0 ], conjSnvArr );

				// Update (N-L+I)-th and (N-L+J)-th columns of matrices A and B: A*Q and B*Q
				zrot( Math.min( K + l, M ), A, strideA1, offsetA + ( ( N - l + j ) * strideA2 ), A, strideA1, offsetA + ( ( N - l + i ) * strideA2 ), csq[ 0 ], snqArr );

				zrot( l, B, strideB1, offsetB + ( ( N - l + j ) * strideB2 ), B, strideB1, offsetB + ( ( N - l + i ) * strideB2 ), csq[ 0 ], snqArr );

				if ( upper ) {
					// Zero out A(K+I, N-L+J) and B(I, N-L+J)
					if ( K + i < M ) {
						ia = oA + ( ( K + i ) * sa1 ) + ( ( N - l + j ) * sa2 );
						Av[ ia ] = ZERO;
						Av[ ia + 1 ] = ZERO;
					}
					ib = oB + ( i * sb1 ) + ( ( N - l + j ) * sb2 );
					Bv[ ib ] = ZERO;
					Bv[ ib + 1 ] = ZERO;
				} else {
					// Zero out A(K+J, N-L+I) and B(J, N-L+I)
					if ( K + j < M ) {
						ia = oA + ( ( K + j ) * sa1 ) + ( ( N - l + i ) * sa2 );
						Av[ ia ] = ZERO;
						Av[ ia + 1 ] = ZERO;
					}
					ib = oB + ( j * sb1 ) + ( ( N - l + i ) * sb2 );
					Bv[ ib ] = ZERO;
					Bv[ ib + 1 ] = ZERO;
				}

				// Ensure that the diagonal elements of A and B are real
				if ( K + i < M ) {
					ia = oA + ( ( K + i ) * sa1 ) + ( ( N - l + i ) * sa2 );
					Av[ ia + 1 ] = ZERO; // zero imaginary part
				}
				if ( K + j < M ) {
					ia = oA + ( ( K + j ) * sa1 ) + ( ( N - l + j ) * sa2 );
					Av[ ia + 1 ] = ZERO;
				}
				ib = oB + ( i * sb1 ) + ( ( N - l + i ) * sb2 );
				Bv[ ib + 1 ] = ZERO;
				ib = oB + ( j * sb1 ) + ( ( N - l + j ) * sb2 );
				Bv[ ib + 1 ] = ZERO;

				// Update unitary matrices U, V, Q, if desired
				if ( wantu && K + j < M ) {
					zrot( M, U, strideU1, offsetU + ( ( K + j ) * strideU2 ), U, strideU1, offsetU + ( ( K + i ) * strideU2 ), csu[ 0 ], snuArr );
				}

				if ( wantv ) {
					zrot( p, V, strideV1, offsetV + ( j * strideV2 ), V, strideV1, offsetV + ( i * strideV2 ), csv[ 0 ], snvArr );
				}

				if ( wantq ) {
					zrot( N, Q, strideQ1, offsetQ + ( ( N - l + j ) * strideQ2 ), Q, strideQ1, offsetQ + ( ( N - l + i ) * strideQ2 ), csq[ 0 ], snqArr );
				}
			}
		}

		if ( !upper ) {
			// The matrices A13 and B13 were lower triangular at the start
			// Of the cycle, and are now upper triangular.
			// Convergence test: test the parallelism of the corresponding
			// Rows of A and B.
			error = ZERO;
			for ( i = 0; i < Math.min( l, M - K ); i++ ) {
				zcopy( l - i, A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ), WORK, strideWork, offsetWork );
				zcopy( l - i, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ), WORK, strideWork, offsetWork + ( l * strideWork ) );
				zlapll( l - i, WORK, strideWork, offsetWork, WORK, strideWork, offsetWork + ( l * strideWork ), ssminArr );
				error = maxnum( error, ssminArr[ 0 ] );
			}

			if ( Math.abs( error ) <= minnum( tola, tolb ) ) {
				// Converged -- jump to post-processing
				break;
			}
		}
	}

	if ( kcycle > MAXIT ) {
		// The algorithm has not converged after MAXIT cycles.
		info = 1;
		ncycle[ 0 ] = kcycle;
		return info;
	}

	// If ERROR <= MIN(TOLA,TOLB), then the algorithm has converged.
	// Compute the generalized singular value pairs (ALPHA, BETA), and
	// Set the triangular matrix R to array A.

	for ( i = 0; i < K; i++ ) {
		ALPHA[ offsetALPHA + ( i * strideALPHA ) ] = ONE;
		BETA[ offsetBETA + ( i * strideBETA ) ] = ZERO;
	}

	for ( i = 0; i < Math.min( l, M - K ); i++ ) {
		// A1 = DBLE( A( K+I, N-L+I ) )  — real part of diagonal
		ia = oA + ( ( K + i ) * sa1 ) + ( ( N - l + i ) * sa2 );
		a1 = Av[ ia ];

		// B1 = DBLE( B( I, N-L+I ) )
		ib = oB + ( i * sb1 ) + ( ( N - l + i ) * sb2 );
		b1 = Bv[ ib ];

		gamma = b1 / a1;

		if ( ( gamma <= HUGENUM ) && ( gamma >= -HUGENUM ) ) {
			// Change sign if necessary
			if ( gamma < ZERO ) {
				zdscal( l - i, -ONE, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ) );
				if ( wantv ) {
					zdscal( p, -ONE, V, strideV1, offsetV + ( i * strideV2 ) );
				}
			}

			dlartg( Math.abs( gamma ), ONE, c, s, r );
			BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ] = c[ 0 ];
			ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ] = s[ 0 ];

			if ( ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ] >= BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ] ) {
				zdscal( l - i, ONE / ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ], A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) );
			} else {
				zdscal( l - i, ONE / BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ], B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ) );
				zcopy( l - i, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ), A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) );
			}
		} else {
			ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ] = ZERO;
			BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ] = ONE;
			zcopy( l - i, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ), A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) );
		}
	}

	// Post-assignment
	for ( i = M; i < K + l; i++ ) {
		ALPHA[ offsetALPHA + ( i * strideALPHA ) ] = ZERO;
		BETA[ offsetBETA + ( i * strideBETA ) ] = ONE;
	}

	if ( K + l < N ) {
		for ( i = K + l; i < N; i++ ) {
			ALPHA[ offsetALPHA + ( i * strideALPHA ) ] = ZERO;
			BETA[ offsetBETA + ( i * strideBETA ) ] = ZERO;
		}
	}

	ncycle[ 0 ] = kcycle;
	return 0;
}


// EXPORTS //

export default ztgsja;
