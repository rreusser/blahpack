/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlacgv from '../../zlacgv/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import ztrmv from '../../../blas/ztrmv/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const NEG_TAU = { 're': 0.0, 'im': 0.0 }; // negTau

const CZERO = new Complex128( 0.0, 0.0 );


// MAIN //

/**
* Forms the triangular factor T of a complex block reflector H = I - V·T·Vᴴ.
*
* Currently only `direct = 'backward'` and `storev = 'rowwise'` are supported.
*
* @private
* @param {('backward')} direct - `'backward'` (direction of reflector application)
* @param {('rowwise')} storev - `'rowwise'` (storage of reflector vectors)
* @param {NonNegativeInteger} N - order of the block reflector
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {Complex128Array} V - matrix of reflector vectors
* @param {integer} strideV1 - stride of first dim of V (complex elements)
* @param {integer} strideV2 - stride of second dim of V (complex elements)
* @param {NonNegativeInteger} offsetV - starting index for V (in complex elements)
* @param {Complex128Array} TAU - array of scalar factors
* @param {integer} strideTAU - stride for TAU (in complex elements)
* @param {NonNegativeInteger} offsetTAU - starting index for TAU (in complex elements)
* @param {Complex128Array} T - output triangular matrix
* @param {integer} strideT1 - stride of first dim of T (complex elements)
* @param {integer} strideT2 - stride of second dim of T (complex elements)
* @param {NonNegativeInteger} offsetT - starting index for T (in complex elements)
* @returns {Complex128Array} `T`
*/
function zlarzt( direct, storev, N, K, V, strideV1, strideV2, offsetV, TAU, strideTAU, offsetTAU, T, strideT1, strideT2, offsetT ) {
	let tauR, tauI, it, j, i;

	// Get Float64 views for element access
	const TAUv = reinterpret( TAU, 0 );
	const Tv = reinterpret( T, 0 );

	// Convert strides and offsets to Float64 units
	const st1 = strideT1 * 2;
	const st2 = strideT2 * 2;
	const stau = strideTAU * 2;
	const oTAU = offsetTAU * 2;
	const oT = offsetT * 2;

	// Iterate from K down to 1 (backward direction)
	for ( i = K - 1; i >= 0; i -= 1 ) {
		tauR = TAUv[ oTAU + (i * stau) ];
		tauI = TAUv[ oTAU + (i * stau) + 1 ];

		if ( tauR === 0.0 && tauI === 0.0 ) {
			// H(i) = I: set T(i:K-1, i) column to zero
			for ( j = i; j < K; j += 1 ) {
				it = oT + (j * st1) + (i * st2);
				Tv[ it ] = 0.0;
				Tv[ it + 1 ] = 0.0;
			}
		} else {
			// General case
			if ( i < K - 1 ) {
				// T(i+1:K-1, i) = -tau(i) * V(i+1:K-1, 1:N) * V(i, 1:N)^H
				// Conjugate V(i, :) in-place
				zlacgv( N, V, strideV2, offsetV + (i * strideV1) );

				// zgemv: T(i+1:K-1, i) = -tau(i) * V(i+1:K-1, 1:N) * V(i, 1:N)
				NEG_TAU.re = -tauR;
				NEG_TAU.im = -tauI;
				zgemv('no-transpose', K - i - 1, N, NEG_TAU, V, strideV1, strideV2, offsetV + (( i + 1 ) * strideV1), V, strideV2, offsetV + (i * strideV1), CZERO, T, strideT1, offsetT + (( i + 1 ) * strideT1) + (i * strideT2));

				// Unconjugate V(i, :)
				zlacgv( N, V, strideV2, offsetV + (i * strideV1) );

				// T(i+1:K-1, i) = T(i+1:K-1, i+1:K-1) * T(i+1:K-1, i)
				ztrmv('lower', 'no-transpose', 'non-unit', K - i - 1, T, strideT1, strideT2, offsetT + (( i + 1 ) * strideT1) + (( i + 1 ) * strideT2), T, strideT1, offsetT + (( i + 1 ) * strideT1) + (i * strideT2));
			}

			// T(i, i) = tau(i)
			it = oT + (i * st1) + (i * st2);
			Tv[ it ] = tauR;
			Tv[ it + 1 ] = tauI;
		}
	}
	return T;
}


// EXPORTS //

export default zlarzt;
