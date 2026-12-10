/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import drot from '../../../blas/drot/lib/base.js';
import dlags2 from '../../dlags2/lib/base.js';
import dlapll from '../../dlapll/lib/base.js';
import dlartg from '../../dlartg/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';


// VARIABLES //

const MAXIT = 40;
const ZERO = 0.0;
const ONE = 1.0;
const HUGENUM = 1.7976931348623157e+308;
const ssminArr = new Float64Array( 1 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const CSU = new Float64Array( 1 );
const SNU = new Float64Array( 1 );
const CSV = new Float64Array( 1 );
const SNV = new Float64Array( 1 );
const CSQ = new Float64Array( 1 );
const SNQ = new Float64Array( 1 );
const C_DTGSJA = new Float64Array( 1 );
const S_DTGSJA = new Float64Array( 1 );
const R_DTGSJA = new Float64Array( 1 );


// MAIN //

/**
* Computes the generalized singular value decomposition (GSVD) of two real
* upper triangular (or trapezoidal) matrices A and B.
*
* On entry, it is assumed that matrices A and B have the forms obtained by
* the preprocessing subroutine DGGSVP.
*
* On exit, Uᵀ·A·Q = D1·(0 R), Vᵀ·B·Q = D2·(0 R), where U, V and Q are
* orthogonal matrices.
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
* @param {Float64Array} A - M-by-N matrix A (overwritten)
* @param {integer} strideA1 - stride of first dimension of A
* @param {integer} strideA2 - stride of second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - P-by-N matrix B (overwritten)
* @param {integer} strideB1 - stride of first dimension of B
* @param {integer} strideB2 - stride of second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {number} tola - convergence tolerance for A
* @param {number} tolb - convergence tolerance for B
* @param {Float64Array} ALPHA - output array for generalized singular values (length N)
* @param {integer} strideALPHA - stride for ALPHA
* @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA
* @param {Float64Array} BETA - output array for generalized singular values (length N)
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {Float64Array} U - M-by-M orthogonal matrix U
* @param {integer} strideU1 - stride of first dimension of U
* @param {integer} strideU2 - stride of second dimension of U
* @param {NonNegativeInteger} offsetU - starting index for U
* @param {Float64Array} V - P-by-P orthogonal matrix V
* @param {integer} strideV1 - stride of first dimension of V
* @param {integer} strideV2 - stride of second dimension of V
* @param {NonNegativeInteger} offsetV - starting index for V
* @param {Float64Array} Q - N-by-N orthogonal matrix Q
* @param {integer} strideQ1 - stride of first dimension of Q
* @param {integer} strideQ2 - stride of second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Float64Array} WORK - workspace array of length 2*N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} ncycle - output: ncycle[0] receives the number of cycles
* @returns {integer} info - 0 for success, 1 if not converged
*/
function dtgsja( jobu, jobv, jobq, M, p, N, K, l, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, tola, tolb, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, WORK, strideWork, offsetWork, ncycle ) {
	const csu = CSU;
	const snu = SNU;
	const csv = CSV;
	const snv = SNV;
	const csq = CSQ;
	const snq = SNQ;
	const c = C_DTGSJA;
	const s = S_DTGSJA;
	const r = R_DTGSJA;
	let kcycle, upper, error, gamma, info, a1, a2, a3, b1, b2, b3, i, j;

	// Decode and test the input parameters
	const initu = ( jobu === 'initialize' );
	const wantu = initu || ( jobu === 'update' );

	const initv = ( jobv === 'initialize' );
	const wantv = initv || ( jobv === 'update' );

	const initq = ( jobq === 'initialize' );
	const wantq = initq || ( jobq === 'update' );

	info = 0;

	// Initialize U, V and Q, if necessary
	if ( initu ) {
		dlaset( 'all', M, M, ZERO, ONE, U, strideU1, strideU2, offsetU );
	}
	if ( initv ) {
		dlaset( 'all', p, p, ZERO, ONE, V, strideV1, strideV2, offsetV );
	}
	if ( initq ) {
		dlaset( 'all', N, N, ZERO, ONE, Q, strideQ1, strideQ2, offsetQ );
	}

	// Loop until convergence
	upper = false;
	for ( kcycle = 1; kcycle <= MAXIT; kcycle++ ) {
		upper = !upper;

		for ( i = 0; i < l - 1; i++ ) {
			for ( j = i + 1; j < l; j++ ) {
				a1 = ZERO;
				a2 = ZERO;
				a3 = ZERO;
				if ( K + i < M ) {
					a1 = A[ offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) ];
				}
				if ( K + j < M ) {
					a3 = A[ offsetA + ( ( K + j ) * strideA1 ) + ( ( N - l + j ) * strideA2 ) ];
				}

				b1 = B[ offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ) ];
				b3 = B[ offsetB + ( j * strideB1 ) + ( ( N - l + j ) * strideB2 ) ];

				if ( upper ) {
					if ( K + i < M ) {
						a2 = A[ offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + j ) * strideA2 ) ];
					}
					b2 = B[ offsetB + ( i * strideB1 ) + ( ( N - l + j ) * strideB2 ) ];
				} else {
					if ( K + j < M ) {
						a2 = A[ offsetA + ( ( K + j ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) ];
					}
					b2 = B[ offsetB + ( j * strideB1 ) + ( ( N - l + i ) * strideB2 ) ];
				}

				dlags2( upper, a1, a2, a3, b1, b2, b3, csu, snu, csv, snv, csq, snq );

				// Update (K+I)-th and (K+J)-th rows of matrix A: U^T*A
				if ( K + j < M ) {
					drot( l, A, strideA2, offsetA + ( ( K + j ) * strideA1 ) + ( ( N - l ) * strideA2 ), A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l ) * strideA2 ), csu[ 0 ], snu[ 0 ]);
				}

				// Update I-th and J-th rows of matrix B: V^T*B
				drot( l, B, strideB2, offsetB + ( j * strideB1 ) + ( ( N - l ) * strideB2 ), B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l ) * strideB2 ), csv[ 0 ], snv[ 0 ]);

				// Update (N-L+I)-th and (N-L+J)-th columns of matrices A and B: A*Q and B*Q
				drot( Math.min( K + l, M ), A, strideA1, offsetA + ( ( N - l + j ) * strideA2 ), A, strideA1, offsetA + ( ( N - l + i ) * strideA2 ), csq[ 0 ], snq[ 0 ]);

				drot( l, B, strideB1, offsetB + ( ( N - l + j ) * strideB2 ), B, strideB1, offsetB + ( ( N - l + i ) * strideB2 ), csq[ 0 ], snq[ 0 ]);

				if ( upper ) {
					if ( K + i < M ) {
						A[ offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + j ) * strideA2 ) ] = ZERO;
					}
					B[ offsetB + ( i * strideB1 ) + ( ( N - l + j ) * strideB2 ) ] = ZERO;
				} else {
					if ( K + j < M ) {
						A[ offsetA + ( ( K + j ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) ] = ZERO;
					}
					B[ offsetB + ( j * strideB1 ) + ( ( N - l + i ) * strideB2 ) ] = ZERO;
				}

				// Update orthogonal matrices U, V, Q, if desired.
				if ( wantu && K + j < M ) {
					drot( M, U, strideU1, offsetU + ( ( K + j ) * strideU2 ), U, strideU1, offsetU + ( ( K + i ) * strideU2 ), csu[ 0 ], snu[ 0 ]);
				}

				if ( wantv ) {
					drot( p, V, strideV1, offsetV + ( j * strideV2 ), V, strideV1, offsetV + ( i * strideV2 ), csv[ 0 ], snv[ 0 ]);
				}

				if ( wantq ) {
					drot( N, Q, strideQ1, offsetQ + ( ( N - l + j ) * strideQ2 ), Q, strideQ1, offsetQ + ( ( N - l + i ) * strideQ2 ), csq[ 0 ], snq[ 0 ]);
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
				dcopy( l - i, A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ), WORK, strideWork, offsetWork);
				dcopy( l - i, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ), WORK, strideWork, offsetWork + ( l * strideWork ));
				dlapll( l - i, WORK, strideWork, offsetWork, WORK, strideWork, offsetWork + ( l * strideWork ), ssminArr);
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
		a1 = A[ offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ) ];
		b1 = B[ offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ) ];
		gamma = b1 / a1;

		if ( ( gamma <= HUGENUM ) && ( gamma >= -HUGENUM ) ) {
			// Change sign if necessary
			if ( gamma < ZERO ) {
				dscal( l - i, -ONE, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ));
				if ( wantv ) {
					dscal( p, -ONE, V, strideV1, offsetV + ( i * strideV2 ) );
				}
			}

			dlartg( Math.abs( gamma ), ONE, c, s, r );
			BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ] = c[ 0 ];
			ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ] = s[ 0 ];

			if ( ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ] >= BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ] ) {
				dscal( l - i, ONE / ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ], A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ));
			} else {
				dscal( l - i, ONE / BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ], B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ));
				dcopy( l - i, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ), A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ));
			}
		} else {
			ALPHA[ offsetALPHA + ( ( K + i ) * strideALPHA ) ] = ZERO;
			BETA[ offsetBETA + ( ( K + i ) * strideBETA ) ] = ONE;
			dcopy( l - i, B, strideB2, offsetB + ( i * strideB1 ) + ( ( N - l + i ) * strideB2 ), A, strideA2, offsetA + ( ( K + i ) * strideA1 ) + ( ( N - l + i ) * strideA2 ));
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

export default dtgsja;
