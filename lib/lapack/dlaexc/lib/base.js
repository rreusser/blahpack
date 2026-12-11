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

import { maxnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlange from '../../dlange/lib/base.js';
import dlanv2 from '../../dlanv2/lib/base.js';
import dlarfg from '../../dlarfg/lib/base.js';
import dlarfx from '../../dlarfx/lib/base.js';
import dlartg from '../../dlartg/lib/base.js';
import dlasy2 from '../../dlasy2/lib/base.js';
import drot from '../../../blas/drot/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const TEN = 10.0;
const LDD = 4;
const LDX = 2;

const EPS = dlamch( 'precision' );
const SMLNUM = dlamch( 'safe-minimum' ) / EPS;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const A_DLAEXC = new Float64Array( 1 );
const B_DLAEXC = new Float64Array( 1 );
const C_OUT = new Float64Array( 1 );
const D_DLAEXC = new Float64Array( 1 );
const RT1R = new Float64Array( 1 );
const RT1I = new Float64Array( 1 );
const RT2R = new Float64Array( 1 );
const RT2I = new Float64Array( 1 );
const CS_OUT = new Float64Array( 1 );
const SN_OUT = new Float64Array( 1 );
const C_DLAEXC = new Float64Array( 1 );
const S_DLAEXC = new Float64Array( 1 );
const R_DLAEXC = new Float64Array( 1 );
const X_DLAEXC = new Float64Array( 4 );
const SCALE = new Float64Array( 1 );
const XNORM = new Float64Array( 1 );
const U_DLAEXC = new Float64Array( 3 );
const TAU = new Float64Array( 1 );
const U1 = new Float64Array( 3 );
const U2 = new Float64Array( 3 );
const TAU1 = new Float64Array( 1 );
const TAU2 = new Float64Array( 1 );


// MAIN //

/**
* Swaps adjacent diagonal blocks T11 and T22 of order 1 or 2 in an upper
* quasi-triangular matrix T by an orthogonal similarity transformation.
*
* T must be in Schur canonical form, i.e., block upper triangular with
* 1-by-1 and 2-by-2 diagonal blocks; each 2-by-2 diagonal block has its
* diagonal elements equal and its off-diagonal elements of opposite sign.
*
* Note: j1 is 1-based (Fortran convention).
*
* @private
* @param {boolean} wantq - if true, accumulate transformation into Q
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} T - the upper quasi-triangular matrix
* @param {integer} strideT1 - stride of the first dimension of T
* @param {integer} strideT2 - stride of the second dimension of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {Float64Array} Q - orthogonal matrix (updated if wantq)
* @param {integer} strideQ1 - stride of the first dimension of Q
* @param {integer} strideQ2 - stride of the second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {integer} j1 - position of first block (0-based)
* @param {NonNegativeInteger} n1 - order of first block (1 or 2)
* @param {NonNegativeInteger} n2 - order of second block (1 or 2)
* @param {Float64Array} WORK - workspace of length N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} info (0=success, 1=swap failed)
*/
function dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, j1, n1, n2, WORK, strideWork, offsetWork ) {
	const a = A_DLAEXC;
	const b = B_DLAEXC;
	const cOut = C_OUT;
	const d = D_DLAEXC;
	const rt1r = RT1R;
	const rt1i = RT1I;
	const rt2r = RT2R;
	const rt2i = RT2I;
	const csOut = CS_OUT;
	const snOut = SN_OUT;
	const c = C_DLAEXC;
	const s = S_DLAEXC;
	const r = R_DLAEXC;
	let thresh, dnorm, scale, xnorm, temp, tau1, tau2, tau, t11;
	let t22, t33, cs, sn, nd, j3, j4, u1, u2, k, D, X, u;

	// j1 is 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	j1 += 1;

	// Quick return
	if ( N === 0 || n1 === 0 || n2 === 0 ) {
		return 0;
	}
	if ( j1 + n1 > N ) {
		return 0;
	}

	const j2 = j1 + 1;
	j3 = j1 + 2;
	j4 = j1 + 3;

	// 1-based i, j: oT + ( i * strideT1 ) + ( j * strideT2 )
	const oT = offsetT - strideT1 - strideT2;
	// 1-based i, j: oQ + ( i * strideQ1 ) + ( j * strideQ2 )
	const oQ = offsetQ - strideQ1 - strideQ2;

	if ( n1 === 1 && n2 === 1 ) {
		// Swap two 1-by-1 blocks
		t11 = T[ oT + ( j1 * strideT1 ) + ( j1 * strideT2 ) ];
		t22 = T[ oT + ( j2 * strideT1 ) + ( j2 * strideT2 ) ];

		// Generate Givens rotation
		dlartg( T[ oT + ( j1 * strideT1 ) + ( j2 * strideT2 ) ], t22 - t11, c, s, r );
		cs = c[ 0 ];
		sn = s[ 0 ];

		// Apply from left and right
		if ( j3 <= N ) {
			drot( N - j1 - 1, T, strideT2, oT + ( j1 * strideT1 ) + ( j3 * strideT2 ), T, strideT2, oT + ( j2 * strideT1 ) + ( j3 * strideT2 ), cs, sn );
		}
		drot( j1 - 1, T, strideT1, oT + strideT1 + ( j1 * strideT2 ), T, strideT1, oT + strideT1 + ( j2 * strideT2 ), cs, sn );

		T[ oT + ( j1 * strideT1 ) + ( j1 * strideT2 ) ] = t22;
		T[ oT + ( j2 * strideT1 ) + ( j2 * strideT2 ) ] = t11;

		if ( wantq ) {
			drot( N, Q, strideQ1, oQ + strideQ1 + ( j1 * strideQ2 ), Q, strideQ1, oQ + strideQ1 + ( j2 * strideQ2 ), cs, sn );
		}
	} else {
		// Larger case: at least one 2-by-2 block
		nd = n1 + n2;

		// Fixed-size algorithm-internal scratch (NOT caller workspace): D holds
		// the order-<=4 diagonal block (4x4 column-major, leading dim LDD=4 => 16
		// elements) and X the order-<=2 Sylvester solution (2x2 column-major,
		// leading dim LDX=2 => 4 elements). Sizes are constant, independent of N.
		D = new Float64Array( 16 );
		X = X_DLAEXC;
		X.fill( 0.0 );

		// Copy the diagonal block into D
		dlacpy( 'all', nd, nd, T, strideT1, strideT2, oT + ( j1 * strideT1 ) + ( j1 * strideT2 ), D, 1, LDD, 0 );
		dnorm = dlange( 'max', nd, nd, D, 1, LDD, 0, WORK, strideWork, offsetWork );

		thresh = maxnum( TEN * EPS * dnorm, SMLNUM );

		// Solve Sylvester equation
		scale = SCALE;
		scale[ 0 ] = 0.0;
		xnorm = XNORM;
		xnorm[ 0 ] = 0.0;
		dlasy2( false, false, -1, n1, n2, D, 1, LDD, 0, D, 1, LDD, n1 * 1 + n1 * LDD, D, 1, LDD, n1 * LDD, scale, X, 1, LDX, 0, xnorm );

		k = n1 + n1 + n2 - 3;

		if ( k === 1 ) {
			// Case: N1=1, N2=2
			u = U_DLAEXC;
			tau = TAU;
			u[ 0 ] = scale[ 0 ];
			u[ 1 ] = X[ 0 ];
			u[ 2 ] = X[ LDX ];
			dlarfg( 3, u, 2, u, 1, 0, tau, 0 );
			u[ 2 ] = ONE;
			t11 = T[ oT + ( j1 * strideT1 ) + ( j1 * strideT2 ) ];

			// Test
			dlarfx( 'left', 3, 3, u, 1, 0, tau[ 0 ], D, 1, LDD, 0, WORK, strideWork, offsetWork );
			dlarfx( 'right', 3, 3, u, 1, 0, tau[ 0 ], D, 1, LDD, 0, WORK, strideWork, offsetWork );

			if ( maxnum( maxnum( Math.abs( D[ 2 ] ), Math.abs( D[ 2 + LDD ] ) ), Math.abs( D[ 2 + 2 * LDD ] - t11 ) ) > thresh ) {
				return 1;
			}

			// Apply to T
			dlarfx( 'left', 3, N - j1 + 1, u, 1, 0, tau[ 0 ], T, strideT1, strideT2, oT + ( j1 * strideT1 ) + ( j1 * strideT2 ), WORK, strideWork, offsetWork );
			dlarfx( 'right', j2, 3, u, 1, 0, tau[ 0 ], T, strideT1, strideT2, oT + strideT1 + ( j1 * strideT2 ), WORK, strideWork, offsetWork );

			T[ oT + ( j3 * strideT1 ) + ( j1 * strideT2 ) ] = ZERO;
			T[ oT + ( j3 * strideT1 ) + ( j2 * strideT2 ) ] = ZERO;
			T[ oT + ( j3 * strideT1 ) + ( j3 * strideT2 ) ] = t11;

			if ( wantq ) {
				dlarfx( 'right', N, 3, u, 1, 0, tau[ 0 ], Q, strideQ1, strideQ2, oQ + strideQ1 + ( j1 * strideQ2 ), WORK, strideWork, offsetWork );
			}
		} else if ( k === 2 ) {
			// Case: N1=2, N2=1
			u = U_DLAEXC;
			tau = TAU;
			u[ 0 ] = -X[ 0 ];
			u[ 1 ] = -X[ 1 ];
			u[ 2 ] = scale[ 0 ];
			dlarfg( 3, u, 0, u, 1, 1, tau, 0 );
			u[ 0 ] = ONE;
			t33 = T[ oT + ( j3 * strideT1 ) + ( j3 * strideT2 ) ];

			// Test
			dlarfx( 'left', 3, 3, u, 1, 0, tau[ 0 ], D, 1, LDD, 0, WORK, strideWork, offsetWork );
			dlarfx( 'right', 3, 3, u, 1, 0, tau[ 0 ], D, 1, LDD, 0, WORK, strideWork, offsetWork );

			if ( maxnum( maxnum( Math.abs( D[ 1 ] ), Math.abs( D[ 2 ] ) ), Math.abs( D[ 0 ] - t33 ) ) > thresh ) {
				return 1;
			}

			// Apply to T
			dlarfx( 'right', j3, 3, u, 1, 0, tau[ 0 ], T, strideT1, strideT2, oT + strideT1 + ( j1 * strideT2 ), WORK, strideWork, offsetWork );
			dlarfx( 'left', 3, N - j1, u, 1, 0, tau[ 0 ], T, strideT1, strideT2, oT + ( j1 * strideT1 ) + ( j2 * strideT2 ), WORK, strideWork, offsetWork );

			T[ oT + ( j1 * strideT1 ) + ( j1 * strideT2 ) ] = t33;
			T[ oT + ( j2 * strideT1 ) + ( j1 * strideT2 ) ] = ZERO;
			T[ oT + ( j3 * strideT1 ) + ( j1 * strideT2 ) ] = ZERO;

			if ( wantq ) {
				dlarfx( 'right', N, 3, u, 1, 0, tau[ 0 ], Q, strideQ1, strideQ2, oQ + strideQ1 + ( j1 * strideQ2 ), WORK, strideWork, offsetWork );
			}
		} else {
			// Case: N1=2, N2=2
			u1 = U1;
			u2 = U2;
			tau1 = TAU1;
			tau2 = TAU2;

			u1[ 0 ] = -X[ 0 ];
			u1[ 1 ] = -X[ 1 ];
			u1[ 2 ] = scale[ 0 ];
			dlarfg( 3, u1, 0, u1, 1, 1, tau1, 0 );
			u1[ 0 ] = ONE;

			temp = -tau1[ 0 ] * ( X[ LDX ] + u1[ 1 ] * X[ 1 + LDX ] );
			u2[ 0 ] = -temp * u1[ 1 ] - X[ 1 + LDX ];
			u2[ 1 ] = -temp * u1[ 2 ];
			u2[ 2 ] = scale[ 0 ];
			dlarfg( 3, u2, 0, u2, 1, 1, tau2, 0 );
			u2[ 0 ] = ONE;

			// Test
			dlarfx( 'left', 3, 4, u1, 1, 0, tau1[ 0 ], D, 1, LDD, 0, WORK, strideWork, offsetWork );
			dlarfx( 'right', 4, 3, u1, 1, 0, tau1[ 0 ], D, 1, LDD, 0, WORK, strideWork, offsetWork );
			dlarfx( 'left', 3, 4, u2, 1, 0, tau2[ 0 ], D, 1, LDD, 1, WORK, strideWork, offsetWork );
			dlarfx( 'right', 4, 3, u2, 1, 0, tau2[ 0 ], D, 1, LDD, LDD, WORK, strideWork, offsetWork );

			if ( maxnum( maxnum( maxnum( Math.abs( D[ 2 ] ), Math.abs( D[ 2 + LDD ] ) ), Math.abs( D[ 3 ] ) ), Math.abs( D[ 3 + LDD ] ) ) > thresh ) {
				return 1;
			}

			// Apply to T
			dlarfx( 'left', 3, N - j1 + 1, u1, 1, 0, tau1[ 0 ], T, strideT1, strideT2, oT + ( j1 * strideT1 ) + ( j1 * strideT2 ), WORK, strideWork, offsetWork );
			dlarfx( 'right', j4, 3, u1, 1, 0, tau1[ 0 ], T, strideT1, strideT2, oT + strideT1 + ( j1 * strideT2 ), WORK, strideWork, offsetWork );
			dlarfx( 'left', 3, N - j1 + 1, u2, 1, 0, tau2[ 0 ], T, strideT1, strideT2, oT + ( j2 * strideT1 ) + ( j1 * strideT2 ), WORK, strideWork, offsetWork );
			dlarfx( 'right', j4, 3, u2, 1, 0, tau2[ 0 ], T, strideT1, strideT2, oT + strideT1 + ( j2 * strideT2 ), WORK, strideWork, offsetWork );

			T[ oT + ( j3 * strideT1 ) + ( j1 * strideT2 ) ] = ZERO;
			T[ oT + ( j3 * strideT1 ) + ( j2 * strideT2 ) ] = ZERO;
			T[ oT + ( j4 * strideT1 ) + ( j1 * strideT2 ) ] = ZERO;
			T[ oT + ( j4 * strideT1 ) + ( j2 * strideT2 ) ] = ZERO;

			if ( wantq ) {
				dlarfx( 'right', N, 3, u1, 1, 0, tau1[ 0 ], Q, strideQ1, strideQ2, oQ + strideQ1 + ( j1 * strideQ2 ), WORK, strideWork, offsetWork );
				dlarfx( 'right', N, 3, u2, 1, 0, tau2[ 0 ], Q, strideQ1, strideQ2, oQ + strideQ1 + ( j2 * strideQ2 ), WORK, strideWork, offsetWork );
			}
		}

		// Standardize the 2-by-2 blocks
		if ( n2 === 2 ) {
			a[ 0 ] = T[ oT + ( j1 * strideT1 ) + ( j1 * strideT2 ) ];
			b[ 0 ] = T[ oT + ( j1 * strideT1 ) + ( j2 * strideT2 ) ];
			cOut[ 0 ] = T[ oT + ( j2 * strideT1 ) + ( j1 * strideT2 ) ];
			d[ 0 ] = T[ oT + ( j2 * strideT1 ) + ( j2 * strideT2 ) ];
			dlanv2( a, b, cOut, d, rt1r, rt1i, rt2r, rt2i, csOut, snOut );
			T[ oT + ( j1 * strideT1 ) + ( j1 * strideT2 ) ] = a[ 0 ];
			T[ oT + ( j1 * strideT1 ) + ( j2 * strideT2 ) ] = b[ 0 ];
			T[ oT + ( j2 * strideT1 ) + ( j1 * strideT2 ) ] = cOut[ 0 ];
			T[ oT + ( j2 * strideT1 ) + ( j2 * strideT2 ) ] = d[ 0 ];
			cs = csOut[ 0 ];
			sn = snOut[ 0 ];
			drot( N - j1 - 1, T, strideT2, oT + ( j1 * strideT1 ) + ( ( j1 + 2 ) * strideT2 ), T, strideT2, oT + ( j2 * strideT1 ) + ( ( j1 + 2 ) * strideT2 ), cs, sn );
			drot( j1 - 1, T, strideT1, oT + strideT1 + ( j1 * strideT2 ), T, strideT1, oT + strideT1 + ( j2 * strideT2 ), cs, sn );
			if ( wantq ) {
				drot( N, Q, strideQ1, oQ + strideQ1 + ( j1 * strideQ2 ), Q, strideQ1, oQ + strideQ1 + ( j2 * strideQ2 ), cs, sn );
			}
		}

		if ( n1 === 2 ) {
			j3 = j1 + n2;
			j4 = j3 + 1;
			a[ 0 ] = T[ oT + ( j3 * strideT1 ) + ( j3 * strideT2 ) ];
			b[ 0 ] = T[ oT + ( j3 * strideT1 ) + ( j4 * strideT2 ) ];
			cOut[ 0 ] = T[ oT + ( j4 * strideT1 ) + ( j3 * strideT2 ) ];
			d[ 0 ] = T[ oT + ( j4 * strideT1 ) + ( j4 * strideT2 ) ];
			dlanv2( a, b, cOut, d, rt1r, rt1i, rt2r, rt2i, csOut, snOut );
			T[ oT + ( j3 * strideT1 ) + ( j3 * strideT2 ) ] = a[ 0 ];
			T[ oT + ( j3 * strideT1 ) + ( j4 * strideT2 ) ] = b[ 0 ];
			T[ oT + ( j4 * strideT1 ) + ( j3 * strideT2 ) ] = cOut[ 0 ];
			T[ oT + ( j4 * strideT1 ) + ( j4 * strideT2 ) ] = d[ 0 ];
			cs = csOut[ 0 ];
			sn = snOut[ 0 ];
			if ( j3 + 2 <= N ) {
				drot( N - j3 - 1, T, strideT2, oT + ( j3 * strideT1 ) + ( ( j3 + 2 ) * strideT2 ), T, strideT2, oT + ( j4 * strideT1 ) + ( ( j3 + 2 ) * strideT2 ), cs, sn );
			}
			drot( j3 - 1, T, strideT1, oT + strideT1 + ( j3 * strideT2 ), T, strideT1, oT + strideT1 + ( j4 * strideT2 ), cs, sn );
			if ( wantq ) {
				drot( N, Q, strideQ1, oQ + strideQ1 + ( j3 * strideQ2 ), Q, strideQ1, oQ + strideQ1 + ( j4 * strideQ2 ), cs, sn );
			}
		}
	}
	return 0;
}


// EXPORTS //

export default dlaexc;
