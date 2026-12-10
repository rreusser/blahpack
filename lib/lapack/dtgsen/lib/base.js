/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, no-mixed-operators */

// MODULES //

import { copysign } from '../../../util.js';
import dtgexc from '../../dtgexc/lib/base.js';
import dtgsyl from '../../dtgsyl/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlassq from '../../dlassq/lib/base.js';
import dlag2 from '../../dlag2/lib/base.js';
import dlacn2 from '../../dlacn2/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const IDIFJB = 3;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const IFST = new Int32Array( 1 );
const ILST = new Int32Array( 1 );
const SCALE = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const SA = new Float64Array( 1 );
const SB = new Float64Array( 1 );
const KASE = new Int32Array( 1 );
const EST = new Float64Array( 1 );
const ISAVE = new Int32Array( 3 );
const SCALE1 = new Float64Array( 1 );
const SCALE2 = new Float64Array( 1 );
const WR1 = new Float64Array( 1 );
const WR2 = new Float64Array( 1 );
const WI = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the dimension M of the selected deflating subspaces, counting a 2-by-2 block (a nonzero subdiagonal `A(k+1,k)`) as selected when either of its eigenvalues is.
*
* @private
* @param {NonNegativeInteger} N - order of A
* @param {Uint8Array} SELECT - boolean selection array of length N
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - starting index for SELECT
* @param {Float64Array} A - N-by-N upper quasi-triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @returns {NonNegativeInteger} M
*/
function selectedDimension( N, SELECT, strideSELECT, offsetSELECT, A, strideA1, strideA2, offsetA ) {
	let pair;
	let m;
	let k;

	m = 0;
	pair = false;
	for ( k = 0; k < N; k++ ) {
		if ( pair ) {
			pair = false;
		} else if ( k < N - 1 ) {
			if ( A[ offsetA + ( ( k + 1 ) * strideA1 ) + ( k * strideA2 ) ] === ZERO ) {
				if ( SELECT[ offsetSELECT + ( k * strideSELECT ) ] ) {
					m += 1;
				}
			} else {
				pair = true;
				if ( SELECT[ offsetSELECT + ( k * strideSELECT ) ] || SELECT[ offsetSELECT + ( ( k + 1 ) * strideSELECT ) ] ) {
					m += 2;
				}
			}
		} else if ( SELECT[ offsetSELECT + ( ( N - 1 ) * strideSELECT ) ] ) {
			m += 1;
		}
	}
	return m;
}

/**
* Returns the reference's LWMIN, both its WORK minimum and the size its workspace query returns: `max(1,4N+16)`, raised to `2M(N-M)` for `ijob` 1, 2, 4 and to `4M(N-M)` for `ijob` 3, 5.
*
* @private
* @param {integer} ijob - job selector (0-5)
* @param {NonNegativeInteger} N - order of A and B
* @param {NonNegativeInteger} m - dimension of the selected subspaces (`selectedDimension`)
* @returns {PositiveInteger} WORK length
*/
function computeOptimalWorkSize( ijob, N, m ) {
	if ( ijob === 1 || ijob === 2 || ijob === 4 ) {
		return Math.max( 1, ( 4 * N ) + 16, 2 * m * ( N - m ) );
	}
	if ( ijob === 3 || ijob === 5 ) {
		return Math.max( 1, ( 4 * N ) + 16, 4 * m * ( N - m ) );
	}
	return Math.max( 1, ( 4 * N ) + 16 );
}

/**
* Returns the smallest WORK length neither the reference nor its DTGSYL calls reject: its LWMIN, raised to `2M(N-M) + 1` when `M(N-M) > 0`, since DTGSYL gets `LWORK - 2M(N-M)` and rejects less than 1 (this only exceeds LWMIN for `ijob` 1, 2, 4, where LWMIN is `2M(N-M)`).
*
* @private
* @param {integer} ijob - job selector (0-5)
* @param {NonNegativeInteger} N - order of A and B
* @param {NonNegativeInteger} m - dimension of the selected subspaces (`selectedDimension`)
* @returns {PositiveInteger} WORK length
*/
function computeMinimalWorkSize( ijob, N, m ) {
	const lwmin = computeOptimalWorkSize( ijob, N, m );
	const n1n2 = m * ( N - m );
	if ( ijob !== 0 && n1n2 > 0 ) {
		return Math.max( lwmin, ( 2 * n1n2 ) + 1 );
	}
	return lwmin;
}

/**
* Returns the reference's LIWMIN, both its IWORK minimum and the size its workspace query returns: `max(1,N+6)` for `ijob` 1, 2, 4, `max(1,2M(N-M),N+6)` for `ijob` 3, 5, and 1 for `ijob` 0.
*
* @private
* @param {integer} ijob - job selector (0-5)
* @param {NonNegativeInteger} N - order of A and B
* @param {NonNegativeInteger} m - dimension of the selected subspaces (`selectedDimension`)
* @returns {PositiveInteger} IWORK length
*/
function computeOptimalIworkSize( ijob, N, m ) {
	if ( ijob === 1 || ijob === 2 || ijob === 4 ) {
		return Math.max( 1, N + 6 );
	}
	if ( ijob === 3 || ijob === 5 ) {
		return Math.max( 1, 2 * m * ( N - m ), N + 6 );
	}
	return 1;
}


// MAIN //

/**
* Reorders the generalized real Schur decomposition of a real matrix pair (A,B).
*
* ## Notes
*
* -   (A,B) must be in generalized real Schur canonical form.
* -   SELECT is a boolean array selecting which eigenvalues to reorder.
* -   `M[0]` on return is the dimension of the selected cluster.
*
* @private
* @param {integer} ijob - job selector (0-5)
* @param {boolean} wantq - whether to update the matrix Q
* @param {boolean} wantz - whether to update the matrix Z
* @param {Uint8Array} SELECT - boolean selection array of length N
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - starting index for SELECT
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {Float64Array} A - N-by-N upper quasi-triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - N-by-N upper triangular matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} ALPHAR - output: real parts of generalized eigenvalues
* @param {integer} strideALPHAR - stride for ALPHAR
* @param {NonNegativeInteger} offsetALPHAR - starting index for ALPHAR
* @param {Float64Array} ALPHAI - output: imaginary parts of generalized eigenvalues
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - starting index for ALPHAI
* @param {Float64Array} BETA - output: denominators of generalized eigenvalues
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {Float64Array} Q - N-by-N orthogonal matrix (updated if wantq)
* @param {integer} strideQ1 - stride of the first dimension of Q
* @param {integer} strideQ2 - stride of the second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Float64Array} Z - N-by-N orthogonal matrix (updated if wantz)
* @param {integer} strideZ1 - stride of the first dimension of Z
* @param {integer} strideZ2 - stride of the second dimension of Z
* @param {NonNegativeInteger} offsetZ - starting index for Z
* @param {Int32Array} M - output: M[0] = dimension of selected cluster
* @param {Float64Array} pl - output: pl[0] = lower bound on PL
* @param {Float64Array} pr - output: pr[0] = lower bound on PR
* @param {Float64Array} DIF - output array of length 2
* @param {integer} strideDIF - stride for DIF
* @param {NonNegativeInteger} offsetDIF - starting index for DIF
* @param {Float64Array} WORK - workspace of length at least `max(1,4N+16)`; for `ijob` 1, 2 or 4, also `2*M*(N-M) + 1` when `M*(N-M) > 0` (the reference documents `2*M*(N-M)`, but its DTGSYL calls get `LWORK - 2*M*(N-M)` and reject less than 1); for `ijob` 3 or 5, also `4*M*(N-M)`; M is the dimension of the selected deflating subspaces
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace of length at least 1; for `ijob` 1, 2 or 4, `max(1,N+6)`; for `ijob` 3 or 5, `max(1,2*M*(N-M),N+6)`
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info (0 = success, 1 = dtgexc reordering failed)
*/
function dtgsen( ijob, wantq, wantz, SELECT, strideSELECT, offsetSELECT, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, M, pl, pr, DIF, strideDIF, offsetDIF, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	const ifst = IFST;
	const ilst = ILST;
	const scale = SCALE;
	const sumsq = SUMSQ;
	let rdscal, dscale, liwmin, result, lwmin, isave, dsum, swap, pair, ierr;
	let info, kase, est, mn2, ijb, n1, n2, ks, kk, sa, sb, k, i;

	info = 0;

	// Caller owns the workspace; derive the available lengths from the provided arrays.
	const lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
	const liwork = Math.floor( ( IWORK.length - offsetIWork ) / Math.abs( strideIWork ) );

	const lquery = ( lwork === -1 || liwork === -1 );

	if ( ijob < 0 || ijob > 5 ) {
		return -1;
	}
	if ( N < 0 ) {
		return -5;
	}

	const eps = dlamch( 'precision' );
	const smlnum = dlamch( 'safe-minimum' ) / eps;
	ierr = 0;

	const wantp = ( ijob === 1 || ijob >= 4 );
	const wantd1 = ( ijob === 2 || ijob === 4 );
	const wantd2 = ( ijob === 3 || ijob === 5 );
	const wantd = wantd1 || wantd2;

	// Count selected eigenvalues
	M[ 0 ] = 0;
	if ( !lquery || ijob !== 0 ) {
		M[ 0 ] = selectedDimension( N, SELECT, strideSELECT, offsetSELECT, A, strideA1, strideA2, offsetA );
	}
	lwmin = computeOptimalWorkSize( ijob, N, M[ 0 ] );
	liwmin = computeOptimalIworkSize( ijob, N, M[ 0 ] );

	WORK[ offsetWork ] = lwmin;
	IWORK[ offsetIWork ] = liwmin;

	if ( lwork < lwmin && !lquery ) {
		return -22;
	}
	if ( liwork < liwmin && !lquery ) {
		return -24;
	}

	if ( lquery ) {
		return info;
	}

	// Quick return if M === N or M === 0
	if ( M[ 0 ] === N || M[ 0 ] === 0 ) {
		if ( wantp ) {
			pl[ 0 ] = ONE;
			pr[ 0 ] = ONE;
		}
		if ( wantd ) {
			dscale = ZERO;
			dsum = ONE;
			for ( i = 0; i < N; i++ ) {
				scale[ 0 ] = dscale;
				sumsq[ 0 ] = dsum;
				dlassq( N, A, strideA1, offsetA + i * strideA2, scale, sumsq );
				dscale = scale[ 0 ];
				dsum = sumsq[ 0 ];
				scale[ 0 ] = dscale;
				sumsq[ 0 ] = dsum;
				dlassq( N, B, strideB1, offsetB + i * strideB2, scale, sumsq );
				dscale = scale[ 0 ];
				dsum = sumsq[ 0 ];
			}
			DIF[ offsetDIF ] = dscale * Math.sqrt( dsum );
			DIF[ offsetDIF + strideDIF ] = DIF[ offsetDIF ];
		}
		computeEigenvalues( N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, wantq, smlnum * eps, WORK, offsetWork );
		WORK[ offsetWork ] = lwmin;
		IWORK[ offsetIWork ] = liwmin;
		return info;
	}

	// Reorder eigenvalues
	ks = 0;
	pair = false;
	for ( k = 0; k < N; k++ ) {
		if ( pair ) {
			pair = false;
		} else {
			swap = !!SELECT[ offsetSELECT + k * strideSELECT ];
			if ( k < N - 1 ) {
				if ( A[ offsetA + ( k + 1 ) * strideA1 + k * strideA2 ] !== ZERO ) {
					pair = true;
					swap = swap || !!SELECT[ offsetSELECT + ( k + 1 ) * strideSELECT ];
				}
			}

			if ( swap ) {
				ks += 1;
				kk = k;
				if ( k !== ks - 1 ) {
					// Dtgexc uses 0-based ifst/ilst
					ifst[ 0 ] = kk;
					ilst[ 0 ] = ks - 1;
					result = dtgexc( wantq, wantz, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, ifst, ilst, WORK, strideWork, offsetWork );
					ierr = result;
				}

				if ( ierr > 0 ) {
					// Reordering failed
					info = 1;
					if ( wantp ) {
						pl[ 0 ] = ZERO;
						pr[ 0 ] = ZERO;
					}
					if ( wantd ) {
						DIF[ offsetDIF ] = ZERO;
						DIF[ offsetDIF + strideDIF ] = ZERO;
					}
					computeEigenvalues( N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, wantq, smlnum * eps, WORK, offsetWork );
					WORK[ offsetWork ] = lwmin;
					IWORK[ offsetIWork ] = liwmin;
					return info;
				}

				if ( pair ) {
					ks += 1;
				}
			}
		}
	}

	if ( wantp ) {
		// Compute reciprocal condition numbers for the cluster
		n1 = M[ 0 ];
		n2 = N - M[ 0 ];
		i = n1;
		ijb = 0;

		// Copy upper-right block of A into WORK
		dlacpy( 'all', n1, n2, A, strideA1, strideA2, offsetA + i * strideA2, WORK, 1, n1, offsetWork );

		// Copy upper-right block of B into WORK(n1*n2+1)
		dlacpy( 'all', n1, n2, B, strideB1, strideB2, offsetB + i * strideB2, WORK, 1, n1, offsetWork + n1 * n2 );

		sa = SA;
		sa[ 0 ] = 0.0;
		sb = SB;
		sb[ 0 ] = 0.0;

		dtgsyl( 'no-transpose', ijb, n1, n2, A, strideA1, strideA2, offsetA, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, WORK, 1, n1, offsetWork, B, strideB1, strideB2, offsetB, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, WORK, 1, n1, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );

		// Compute PL
		rdscal = ZERO;
		dsum = ONE;
		scale[ 0 ] = rdscal;
		sumsq[ 0 ] = dsum;
		dlassq( n1 * n2, WORK, 1, offsetWork, scale, sumsq );
		rdscal = scale[ 0 ];
		dsum = sumsq[ 0 ];
		pl[ 0 ] = rdscal * Math.sqrt( dsum );
		if ( pl[ 0 ] === ZERO ) {
			pl[ 0 ] = ONE;
		} else {
			pl[ 0 ] = sa[ 0 ] / ( Math.sqrt( sa[ 0 ] * sa[ 0 ] / pl[ 0 ] + pl[ 0 ] ) * Math.sqrt( pl[ 0 ] ) );
		}

		// Compute PR
		rdscal = ZERO;
		dsum = ONE;
		scale[ 0 ] = rdscal;
		sumsq[ 0 ] = dsum;
		dlassq( n1 * n2, WORK, 1, offsetWork + n1 * n2, scale, sumsq );
		rdscal = scale[ 0 ];
		dsum = sumsq[ 0 ];
		pr[ 0 ] = rdscal * Math.sqrt( dsum );
		if ( pr[ 0 ] === ZERO ) {
			pr[ 0 ] = ONE;
		} else {
			pr[ 0 ] = sa[ 0 ] / ( Math.sqrt( sa[ 0 ] * sa[ 0 ] / pr[ 0 ] + pr[ 0 ] ) * Math.sqrt( pr[ 0 ] ) );
		}
	}

	if ( wantd ) {
		n1 = M[ 0 ];
		n2 = N - M[ 0 ];
		i = n1;

		if ( wantd1 ) {
			// Compute DIF(1) and DIF(2) using Frobenius norm (IDIFJB)
			ijb = IDIFJB;
			sa = SA;
			sa[ 0 ] = 0.0;
			sb = SB;
			sb[ 0 ] = 0.0;

			// DIF(1): forward problem
			dtgsyl( 'no-transpose', ijb, n1, n2, A, strideA1, strideA2, offsetA, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, WORK, 1, n1, offsetWork, B, strideB1, strideB2, offsetB, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, WORK, 1, n1, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );
			DIF[ offsetDIF ] = sb[ 0 ];

			// DIF(2): reversed problem
			dtgsyl( 'no-transpose', ijb, n2, n1, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, A, strideA1, strideA2, offsetA, WORK, 1, n2, offsetWork, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, B, strideB1, strideB2, offsetB, WORK, 1, n2, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );
			DIF[ offsetDIF + strideDIF ] = sb[ 0 ];
		} else {
			// Compute DIF(1) and DIF(2) using one-norm estimation (dlacn2)
			ijb = 0;
			mn2 = 2 * n1 * n2;
			sa = SA;
			sa[ 0 ] = 0.0;
			sb = SB;
			sb[ 0 ] = 0.0;

			// Estimate DIF(1)
			kase = KASE;
			kase[ 0 ] = 0;
			est = EST;
			est[ 0 ] = ZERO;
			isave = ISAVE;
			isave.fill( 0 );

			while ( true ) { // eslint-disable-line no-constant-condition
				dlacn2( mn2, WORK, 1, offsetWork + mn2, WORK, 1, offsetWork, IWORK, strideIWork, offsetIWork, est, kase, isave, 1, 0 );
				if ( kase[ 0 ] === 0 ) {
					break;
				}
				if ( kase[ 0 ] === 1 ) {
					// Forward: solve (A11, B11) * X - X * (A22, B22) = WORK
					dtgsyl( 'no-transpose', ijb, n1, n2, A, strideA1, strideA2, offsetA, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, WORK, 1, n1, offsetWork, B, strideB1, strideB2, offsetB, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, WORK, 1, n1, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );
				} else {
					// Transpose: solve (A11, B11)^T * X - X * (A22, B22)^T = WORK
					dtgsyl( 'transpose', ijb, n1, n2, A, strideA1, strideA2, offsetA, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, WORK, 1, n1, offsetWork, B, strideB1, strideB2, offsetB, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, WORK, 1, n1, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );
				}
			}
			DIF[ offsetDIF ] = sa[ 0 ] / est[ 0 ];

			// Estimate DIF(2)
			kase[ 0 ] = 0;
			est[ 0 ] = ZERO;
			isave[ 0 ] = 0;
			isave[ 1 ] = 0;
			isave[ 2 ] = 0;

			while ( true ) { // eslint-disable-line no-constant-condition
				dlacn2( mn2, WORK, 1, offsetWork + mn2, WORK, 1, offsetWork, IWORK, strideIWork, offsetIWork, est, kase, isave, 1, 0 );
				if ( kase[ 0 ] === 0 ) {
					break;
				}
				if ( kase[ 0 ] === 1 ) {
					// Forward: solve (A22, B22) * X - X * (A11, B11) = WORK
					dtgsyl( 'no-transpose', ijb, n2, n1, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, A, strideA1, strideA2, offsetA, WORK, 1, n2, offsetWork, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, B, strideB1, strideB2, offsetB, WORK, 1, n2, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );
				} else {
					// Transpose: solve (A22, B22)^T * X - X * (A11, B11)^T = WORK
					dtgsyl( 'transpose', ijb, n2, n1, A, strideA1, strideA2, offsetA + i * strideA1 + i * strideA2, A, strideA1, strideA2, offsetA, WORK, 1, n2, offsetWork, B, strideB1, strideB2, offsetB + i * strideB1 + i * strideB2, B, strideB1, strideB2, offsetB, WORK, 1, n2, offsetWork + n1 * n2, sa, sb, WORK, 1, offsetWork + 2 * n1 * n2, IWORK, strideIWork, offsetIWork );
				}
			}
			DIF[ offsetDIF + strideDIF ] = sa[ 0 ] / est[ 0 ];
		}
	}

	// Compute generalized eigenvalues
	computeEigenvalues( N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, wantq, smlnum * eps, WORK, offsetWork );

	WORK[ offsetWork ] = lwmin;
	IWORK[ offsetIWork ] = liwmin;

	return info;
}

/**
* Computes generalized eigenvalues from the diagonal blocks of the.
* generalized Schur form (A, B).
*
* For 2-by-2 diagonal blocks, uses dlag2 to extract the eigenvalues.
* For 1-by-1 blocks, flips the sign of the row in A, B, and Q if
* the corresponding diagonal entry of B is negative.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @param {Float64Array} A - upper quasi-triangular matrix
* @param {integer} strideA1 - row stride for A
* @param {integer} strideA2 - column stride for A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - upper triangular matrix
* @param {integer} strideB1 - row stride for B
* @param {integer} strideB2 - column stride for B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} Q - orthogonal matrix
* @param {integer} strideQ1 - row stride for Q
* @param {integer} strideQ2 - column stride for Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Float64Array} ALPHAR - output: real parts
* @param {integer} strideALPHAR - stride for ALPHAR
* @param {NonNegativeInteger} offsetALPHAR - starting index for ALPHAR
* @param {Float64Array} ALPHAI - output: imaginary parts
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - starting index for ALPHAI
* @param {Float64Array} BETA - output: denominators
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {boolean} wantq - whether Q is being maintained
* @param {number} safmin - safe minimum times machine epsilon
* @param {Float64Array} WORK - workspace (at least 8 elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK
*/
function computeEigenvalues( N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, wantq, safmin, WORK, offsetWork ) { // eslint-disable-line max-len, max-params
	const scale1 = SCALE1;
	const scale2 = SCALE2;
	scale2[ 0 ] = 0.0;
	const wr1 = WR1;
	const wr2 = WR2;
	const wi = WI;
	let pair, k, j;

	pair = false;
	for ( k = 0; k < N; k++ ) {
		if ( pair ) {
			pair = false;
		} else if ( k < N - 1 && A[ offsetA + ( k + 1 ) * strideA1 + k * strideA2 ] !== ZERO ) {
			pair = true;

			// 2-by-2 block: extract into WORK as 2-by-2 column-major then call dlag2
			WORK[ offsetWork ] = A[ offsetA + k * strideA1 + k * strideA2 ];
			WORK[ offsetWork + 1 ] = A[ offsetA + ( k + 1 ) * strideA1 + k * strideA2 ];
			WORK[ offsetWork + 2 ] = A[ offsetA + k * strideA1 + ( k + 1 ) * strideA2 ];
			WORK[ offsetWork + 3 ] = A[ offsetA + ( k + 1 ) * strideA1 + ( k + 1 ) * strideA2 ];
			WORK[ offsetWork + 4 ] = B[ offsetB + k * strideB1 + k * strideB2 ];
			WORK[ offsetWork + 5 ] = B[ offsetB + ( k + 1 ) * strideB1 + k * strideB2 ];
			WORK[ offsetWork + 6 ] = B[ offsetB + k * strideB1 + ( k + 1 ) * strideB2 ];
			WORK[ offsetWork + 7 ] = B[ offsetB + ( k + 1 ) * strideB1 + ( k + 1 ) * strideB2 ];

			// dlag2( A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, safmin )

			// Using column-major 2x2 layout: stride1=1, stride2=2
			dlag2( WORK, 1, 2, offsetWork, WORK, 1, 2, offsetWork + 4, safmin, scale1, scale2, wr1, wr2, wi );

			BETA[ offsetBETA + k * strideBETA ] = scale1[ 0 ];
			BETA[ offsetBETA + ( k + 1 ) * strideBETA ] = scale2[ 0 ];
			ALPHAR[ offsetALPHAR + k * strideALPHAR ] = wr1[ 0 ];
			ALPHAR[ offsetALPHAR + ( k + 1 ) * strideALPHAR ] = wr2[ 0 ];
			ALPHAI[ offsetALPHAI + k * strideALPHAI ] = wi[ 0 ];
			ALPHAI[ offsetALPHAI + ( k + 1 ) * strideALPHAI ] = -wi[ 0 ];
		} else {
			// 1-by-1 block
			if ( copysign( ONE, B[ offsetB + k * strideB1 + k * strideB2 ] ) < ZERO ) {
				// Flip sign of row k in A, B, and optionally Q
				for ( j = 0; j < N; j++ ) {
					A[ offsetA + k * strideA1 + j * strideA2 ] = -A[ offsetA + k * strideA1 + j * strideA2 ];
					B[ offsetB + k * strideB1 + j * strideB2 ] = -B[ offsetB + k * strideB1 + j * strideB2 ];
					if ( wantq ) {
						Q[ offsetQ + j * strideQ1 + k * strideQ2 ] = -Q[ offsetQ + j * strideQ1 + k * strideQ2 ];
					}
				}
			}

			ALPHAR[ offsetALPHAR + k * strideALPHAR ] = A[ offsetA + k * strideA1 + k * strideA2 ];
			ALPHAI[ offsetALPHAI + k * strideALPHAI ] = ZERO;
			BETA[ offsetBETA + k * strideBETA ] = B[ offsetB + k * strideB1 + k * strideB2 ];
		}
	}
}


// EXPORTS //

export default dtgsen;
export { selectedDimension, computeOptimalWorkSize, computeMinimalWorkSize, computeOptimalIworkSize };
