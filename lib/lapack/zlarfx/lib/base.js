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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret, real, imag } from '../../../util.js';
import zlarf from '../../zlarf/lib/base.js';


// VARIABLES //

const tauArr = new Complex128Array( 1 ); // scratch, zeroed where it was allocated


// MAIN //

/**
* Applies an elementary reflector H to a complex M-by-N matrix C, from either the left or the right.
*
* H is represented in the form:
*
* `H = I - tau * v * v^H`
*
* where tau is a complex scalar and v is a complex vector.
*
* If tau = 0, then H is taken to be the unit matrix.
*
* This version uses inline code if H has order <= 10.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {Complex128Array} v - the vector v in the reflector
* @param {integer} strideV - stride for v (in complex elements)
* @param {NonNegativeInteger} offsetV - starting index for v (in complex elements)
* @param {Complex128} tau - the complex scalar tau
* @param {Complex128Array} C - the M-by-N matrix
* @param {integer} strideC1 - stride of the first dimension of C (complex elements)
* @param {integer} strideC2 - stride of the second dimension of C (complex elements)
* @param {NonNegativeInteger} offsetC - starting index for C (in complex elements)
* @param {Complex128Array} WORK - caller-owned workspace, referenced only by the general-order path (H order > 10); length N if side=`'left'`, length M if side=`'right'`
* @param {integer} strideWork - stride for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @returns {Complex128Array}
*/
function zlarfx( side, M, N, v, strideV, offsetV, tau, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) {
	let sumR, sumI, viR, viI, tiR, tiI, cR, cI, vr, tr, ic, j, i;

	const tauR = real( tau );
	const tauI = imag( tau );

	// Quick return if tau = 0
	if ( tauR === 0.0 && tauI === 0.0 ) {
		return C;
	}

	const cv = reinterpret( C, 0 );
	const vv = reinterpret( v, 0 );
	const sv = strideV * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;
	const ov = offsetV * 2;
	const oc = offsetC * 2;

	if ( side === 'left' ) {
		// Form H * C, where H has order M.
		if ( M >= 1 && M <= 10 ) {
			// Inline application (order <= 10 uses no workspace). Reading `v`
			// directly avoids allocating temporaries; the conj(V(k)) and
			// tau*V(k) expressions reproduce the reference bit-for-bit.
			if ( M === 1 ) {
				// T1 = ONE - ( TAU*V(1) )*DCONJG( V(1) ), in the reference's order; ONE is complex, so its +0 imaginary part is kept (ticket 0152).
				viR = vv[ ov ];
				viI = vv[ ov + 1 ];
				vr = ( tauR * viR ) - ( tauI * viI ); // TAU*V(1)
				tiI = ( tauR * viI ) + ( tauI * viR );
				tr = 1.0 - ( ( vr * viR ) - ( tiI * -viI ) );
				tiR = 0.0 - ( ( vr * -viI ) + ( tiI * viR ) );

				// C(1,j) = t1 * C(1,j) for each column.
				for ( j = 0; j < N; j += 1 ) {
					ic = oc + ( j * sc2 );
					cR = cv[ ic ];
					cI = cv[ ic + 1 ];
					cv[ ic ] = ( tr * cR ) - ( tiR * cI );
					cv[ ic + 1 ] = ( tr * cI ) + ( tiR * cR );
				}
				return C;
			}
			// General unrolled case for M = 2..10.
			for ( j = 0; j < N; j += 1 ) {
				// SUM = conj(V(1))*C(1,j) + ... + conj(V(M))*C(M,j), starting from the first product as the reference does (ticket 0163: 0.0 + -0 would be +0)
				ic = oc + ( j * sc2 );
				cR = cv[ ic ];
				cI = cv[ ic + 1 ];
				viR = vv[ ov ];
				viI = -vv[ ov + 1 ]; // conj(V(1))
				sumR = ( viR * cR ) - ( viI * cI );
				sumI = ( viR * cI ) + ( viI * cR );
				for ( i = 1; i < M; i += 1 ) {
					ic = oc + ( i * sc1 ) + ( j * sc2 );
					cR = cv[ ic ];
					cI = cv[ ic + 1 ];
					viR = vv[ ov + ( i * sv ) ];
					viI = -vv[ ov + ( i * sv ) + 1 ]; // conj(V(k))
					sumR += ( viR * cR ) - ( viI * cI );
					sumI += ( viR * cI ) + ( viI * cR );
				}

				// C(k,j) -= SUM * ( tau * V(k) )
				for ( i = 0; i < M; i += 1 ) {
					ic = oc + ( i * sc1 ) + ( j * sc2 );
					viR = vv[ ov + ( i * sv ) ];
					viI = vv[ ov + ( i * sv ) + 1 ];
					tiR = ( tauR * viR ) - ( tauI * viI ); // tau * V(k)
					tiI = ( tauR * viI ) + ( tauI * viR );
					cv[ ic ] -= ( sumR * tiR ) - ( sumI * tiI );
					cv[ ic + 1 ] -= ( sumR * tiI ) + ( sumI * tiR );
				}
			}
			return C;
		}
		// Fallback to general zlarf (uses the caller-owned WORK, length N).
		reinterpret( tauArr, 0 ).fill( 0.0 );
		tauArr.set( [ tauR, tauI ], 0 );
		zlarf( 'left', M, N, v, strideV, offsetV, tauArr, 0, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork );
		return C;
	}

	// Form C * H, where H has order N.
	if ( N >= 1 && N <= 10 ) {
		// Inline application (order <= 10 uses no workspace). Reading `v`
		// directly avoids allocating temporaries; the V(k) and tau*conj(V(k))
		// expressions reproduce the reference bit-for-bit.
		if ( N === 1 ) {
			// T1 = ONE - ( TAU*V(1) )*DCONJG( V(1) ), in the reference's order; ONE is complex, so its +0 imaginary part is kept (ticket 0152).
			viR = vv[ ov ];
			viI = vv[ ov + 1 ];
			vr = ( tauR * viR ) - ( tauI * viI ); // TAU*V(1)
			tiI = ( tauR * viI ) + ( tauI * viR );
			tr = 1.0 - ( ( vr * viR ) - ( tiI * -viI ) );
			tiR = 0.0 - ( ( vr * -viI ) + ( tiI * viR ) );

			// C(j,1) = t1 * C(j,1) for each row.
			for ( j = 0; j < M; j += 1 ) {
				ic = oc + ( j * sc1 );
				cR = cv[ ic ];
				cI = cv[ ic + 1 ];
				cv[ ic ] = ( tr * cR ) - ( tiR * cI );
				cv[ ic + 1 ] = ( tr * cI ) + ( tiR * cR );
			}
			return C;
		}
		// General unrolled case for N = 2..10.
		for ( j = 0; j < M; j += 1 ) {
			// SUM = V(1)*C(j,1) + ... + V(N)*C(j,N), starting from the first product as the reference does (ticket 0163: 0.0 + -0 would be +0)
			ic = oc + ( j * sc1 );
			cR = cv[ ic ];
			cI = cv[ ic + 1 ];
			viR = vv[ ov ];
			viI = vv[ ov + 1 ]; // V(1)
			sumR = ( viR * cR ) - ( viI * cI );
			sumI = ( viR * cI ) + ( viI * cR );
			for ( i = 1; i < N; i += 1 ) {
				ic = oc + ( j * sc1 ) + ( i * sc2 );
				cR = cv[ ic ];
				cI = cv[ ic + 1 ];
				viR = vv[ ov + ( i * sv ) ];
				viI = vv[ ov + ( i * sv ) + 1 ]; // V(k)
				sumR += ( viR * cR ) - ( viI * cI );
				sumI += ( viR * cI ) + ( viI * cR );
			}

			// C(j,k) -= SUM * ( tau * conj(V(k)) )
			for ( i = 0; i < N; i += 1 ) {
				ic = oc + ( j * sc1 ) + ( i * sc2 );
				viR = vv[ ov + ( i * sv ) ];
				viI = vv[ ov + ( i * sv ) + 1 ];
				tiR = ( tauR * viR ) + ( tauI * viI ); // tau * conj(V(k))
				tiI = -( tauR * viI ) + ( tauI * viR );
				cv[ ic ] -= ( sumR * tiR ) - ( sumI * tiI );
				cv[ ic + 1 ] -= ( sumR * tiI ) + ( sumI * tiR );
			}
		}
		return C;
	}
	// Fallback to general zlarf (uses the caller-owned WORK, length M).
	reinterpret( tauArr, 0 ).fill( 0.0 );
	tauArr.set( [ tauR, tauI ], 0 );
	zlarf( 'right', M, N, v, strideV, offsetV, tauArr, 0, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork );
	return C;
}


// EXPORTS //

export default zlarfx;
