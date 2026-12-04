/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import dtrmm from '../../../blas/dtrmm/lib/base.js';
import dgemm from '../../../blas/dgemm/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';


// MAIN //

/**
* Forms the triangular factor T of a real block reflector H of order N, which is defined as a product of K elementary reflectors.
*
* If DIRECT = 'F', H = H(1) H(2) ... H(k) and T is upper triangular.
* If DIRECT = 'B', H = H(k) ... H(2) H(1) and T is lower triangular.
*
* T is formed recursively: K is split into halves of L = floor(K/2) and K-L
* reflectors, the T factor of each half is formed by a recursive call, and the
* off-diagonal block is assembled with DTRMM/DGEMM.
*
* @private
* @param {('forward'|'backward')} direct - `'forward'` or `'backward'`
* @param {('columnwise'|'rowwise')} storev - `'columnwise'` or `'rowwise'`
* @param {NonNegativeInteger} N - order of the block reflector
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {Float64Array} V - matrix of reflector vectors
* @param {integer} strideV1 - stride of first dim of V
* @param {integer} strideV2 - stride of second dim of V
* @param {NonNegativeInteger} offsetV - starting index for V
* @param {Float64Array} TAU - array of scalar factors
* @param {integer} strideTAU - stride for TAU
* @param {NonNegativeInteger} offsetTAU - starting index for TAU
* @param {Float64Array} T - output triangular matrix
* @param {integer} strideT1 - stride of first dim of T
* @param {integer} strideT2 - stride of second dim of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @returns {Float64Array} `T`
*/
function dlarft( direct, storev, N, K, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT ) {
	let dirf, colv, KL, L, i, j;

	// Quick return if possible
	if ( N === 0 || K === 0 ) {
		return T;
	}

	// Base case
	if ( N === 1 || K === 1 ) {
		T[ offsetT ] = TAU[ offsetTAU ];
		return T;
	}

	// Beginning of the recursive call: L reflectors in one half, K-L in the other
	L = Math.floor( K / 2 );
	KL = K - L;

	dirf = ( direct === 'forward' );
	colv = ( storev === 'columnwise' );

	if ( dirf && colv ) {
		// QR: V is lower trapezoidal (N-by-K); T is upper triangular

		// T_{1,1}: factor of the first L reflectors
		dlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}: factor of the last K-L reflectors
		dlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), TAU, strideTAU, offsetTAU + ( L * strideTAU ), T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ) );

		// T_{1,2} = V_{2,1}^T
		for ( j = 0; j < L; j++ ) {
			for ( i = 0; i < KL; i++ ) {
				T[ offsetT + ( j * strideT1 ) + ( ( L + i ) * strideT2 ) ] = V[ offsetV + ( ( L + i ) * strideV1 ) + ( j * strideV2 ) ];
			}
		}

		// T_{1,2} = T_{1,2} * V_{2,2} (unit lower triangular)
		dtrmm( 'right', 'lower', 'no-transpose', 'unit', L, KL, 1.0, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = V_{3,1}^T * V_{3,2} + T_{1,2}
		dgemm( 'transpose', 'no-transpose', L, KL, N - K, 1.0, V, strideV1, strideV2, offsetV + ( K * strideV1 ), V, strideV1, strideV2, offsetV + ( K * strideV1 ) + ( L * strideV2 ), 1.0, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = -T_{1,1} * T_{1,2}
		dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', L, KL, -1.0, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = T_{1,2} * T_{2,2}
		dtrmm( 'right', 'upper', 'no-transpose', 'non-unit', L, KL, 1.0, T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );
	} else if ( dirf ) {
		// LQ: V is upper trapezoidal (K-by-N); T is upper triangular

		// T_{1,1}
		dlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}
		dlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), TAU, strideTAU, offsetTAU + ( L * strideTAU ), T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ) );

		// T_{1,2} = V_{1,2}
		dlacpy( 'all', L, KL, V, strideV1, strideV2, offsetV + ( L * strideV2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = T_{1,2} * V_{2,2}^T (unit upper triangular)
		dtrmm( 'right', 'upper', 'transpose', 'unit', L, KL, 1.0, V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( L * strideV2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = V_{1,3} * V_{2,3}^T + T_{1,2}
		dgemm( 'no-transpose', 'transpose', L, KL, N - K, 1.0, V, strideV1, strideV2, offsetV + ( K * strideV2 ), V, strideV1, strideV2, offsetV + ( L * strideV1 ) + ( K * strideV2 ), 1.0, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = -T_{1,1} * T_{1,2}
		dtrmm( 'left', 'upper', 'no-transpose', 'non-unit', L, KL, -1.0, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( L * strideT2 ) );

		// T_{1,2} = T_{1,2} * T_{2,2}
		dtrmm( 'right', 'upper', 'no-transpose', 'non-unit', L, KL, 1.0, T, strideT1, strideT2, offsetT + ( L * strideT1 ) + ( L * strideT2 ), T, strideT1, strideT2, offsetT + ( L * strideT2 ) );
	} else if ( colv ) {
		// QL: V is "upper" trapezoidal with the unit triangle in its last K rows (N-by-K); T is lower triangular

		// T_{1,1}: factor of the first K-L reflectors
		dlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}: factor of the last L reflectors
		dlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV + ( KL * strideV2 ), TAU, strideTAU, offsetTAU + ( KL * strideTAU ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ) );

		// T_{2,1} = V_{2,2}^T
		for ( j = 0; j < KL; j++ ) {
			for ( i = 0; i < L; i++ ) {
				T[ offsetT + ( ( KL + i ) * strideT1 ) + ( j * strideT2 ) ] = V[ offsetV + ( ( N - K + j ) * strideV1 ) + ( ( KL + i ) * strideV2 ) ];
			}
		}

		// T_{2,1} = T_{2,1} * V_{2,1} (unit upper triangular)
		dtrmm( 'right', 'upper', 'no-transpose', 'unit', L, KL, 1.0, V, strideV1, strideV2, offsetV + ( ( N - K ) * strideV1 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = V_{1,2}^T * V_{1,1} + T_{2,1}
		dgemm( 'transpose', 'no-transpose', L, KL, N - K, 1.0, V, strideV1, strideV2, offsetV + ( KL * strideV2 ), V, strideV1, strideV2, offsetV, 1.0, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = -T_{2,2} * T_{2,1}
		dtrmm( 'left', 'lower', 'no-transpose', 'non-unit', L, KL, -1.0, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = T_{2,1} * T_{1,1}
		dtrmm( 'right', 'lower', 'no-transpose', 'non-unit', L, KL, 1.0, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );
	} else {
		// RQ: V is "lower" trapezoidal with the unit triangle in its last K columns (K-by-N); T is lower triangular

		// T_{1,1}
		dlarft( direct, storev, N - L, KL, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT );

		// T_{2,2}
		dlarft( direct, storev, N, L, V, strideV1, strideV2, offsetV + ( KL * strideV1 ), TAU, strideTAU, offsetTAU + ( KL * strideTAU ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ) );

		// T_{2,1} = V_{2,2}
		dlacpy( 'all', L, KL, V, strideV1, strideV2, offsetV + ( KL * strideV1 ) + ( ( N - K ) * strideV2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = T_{2,1} * V_{1,2}^T (unit lower triangular)
		dtrmm( 'right', 'lower', 'transpose', 'unit', L, KL, 1.0, V, strideV1, strideV2, offsetV + ( ( N - K ) * strideV2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = V_{2,1} * V_{1,1}^T + T_{2,1}
		dgemm( 'no-transpose', 'transpose', L, KL, N - K, 1.0, V, strideV1, strideV2, offsetV + ( KL * strideV1 ), V, strideV1, strideV2, offsetV, 1.0, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = -T_{2,2} * T_{2,1}
		dtrmm( 'left', 'lower', 'no-transpose', 'non-unit', L, KL, -1.0, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) + ( KL * strideT2 ), T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );

		// T_{2,1} = T_{2,1} * T_{1,1}
		dtrmm( 'right', 'lower', 'no-transpose', 'non-unit', L, KL, 1.0, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + ( KL * strideT1 ) );
	}
	return T;
}


// EXPORTS //

export default dlarft;
