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
import { reinterpret } from '../../../util.js';
import zlartg from '../../zlartg/lib/base.js';
import zrot from '../../zrot/lib/base.js';


// VARIABLES //

const fIn = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const gIn = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const sArr = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const rArr = new Complex128Array( 1 ); // scratch, zeroed where it was allocated

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const C_ARR = new Float64Array( 1 );
const SN = new Float64Array( 2 );
const CONJ_SN = new Float64Array( 2 );


// MAIN //

/**
* Reorders the Schur factorization of a complex matrix A = Q·T·Qᴴ, so that
* the diagonal element of T with row index IFST is moved to row ILST.
*
* The Schur form T is reordered by a unitary similarity transformation
* Zᴴ · T · Z, and optionally the matrix Q of Schur vectors is updated by
* postmultiplication with Z.
*
* In the complex case, T is upper triangular (no 2x2 blocks), so this is
* simpler than the real case (dtrexc).
*
* Note: IFST and ILST are 1-based (Fortran convention).
*
* @private
* @param {('none'|'update')} compq - `'update'` to update Q, `'none'` to not update Q
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Complex128Array} T - the upper triangular Schur matrix
* @param {integer} strideT1 - stride of the first dimension of T (complex elements)
* @param {integer} strideT2 - stride of the second dimension of T (complex elements)
* @param {NonNegativeInteger} offsetT - starting index for T (complex elements)
* @param {Complex128Array} Q - unitary matrix (updated if compq=`'update'`)
* @param {integer} strideQ1 - stride of the first dimension of Q (complex elements)
* @param {integer} strideQ2 - stride of the second dimension of Q (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
* @param {integer} ifst - row index of the element to move (0-based)
* @param {integer} ilst - target row index (0-based)
* @returns {integer} info - 0 on success
*/
function ztrexc( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst ) {
	let t11R, t11I, t22R, t22I, cs, m1, m2, m3, k;

	// ifst and ilst are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ifst += 1;
	ilst += 1;

	const wantq = ( compq === 'update' );

	// Quick return
	if ( N <= 1 || ifst === ilst ) {
		return 0;
	}

	const Tv = reinterpret( T, 0 );
	const st1 = strideT1 * 2;
	const st2 = strideT2 * 2;
	const oT = offsetT * 2;

	// Working arrays for zlartg
	const fInv = reinterpret( fIn, 0 );
	fInv.fill( 0.0 );
	const gInv = reinterpret( gIn, 0 );
	gInv.fill( 0.0 );
	const cArr = C_ARR;
	const snv = reinterpret( sArr, 0 );
	snv.fill( 0.0 );
	reinterpret( rArr, 0 ).fill( 0.0 );
	const sn = SN;
	const conjSn = CONJ_SN;

	if ( ifst < ilst ) {
		m1 = 0;
		m2 = -1;
		m3 = 1;
	} else {
		m1 = -1;
		m2 = 0;
		m3 = -1;
	}

	for ( k = ifst + m1; ( m3 > 0 ) ? ( k <= ilst + m2 ) : ( k >= ilst + m2 ); k += m3 ) {
		// k is 1-based Fortran index
		// T11 = T(k,k), T22 = T(k+1,k+1)
		t11R = Tv[ oT + ( k - 1 ) * st1 + ( k - 1 ) * st2 ];
		t11I = Tv[ oT + ( k - 1 ) * st1 + ( k - 1 ) * st2 + 1 ];
		t22R = Tv[ oT + k * st1 + k * st2 ];
		t22I = Tv[ oT + k * st1 + k * st2 + 1 ];

		// Compute Givens rotation: zlartg( T(k,k+1), T22-T11 )
		fInv[ 0 ] = Tv[ oT + ( k - 1 ) * st1 + k * st2 ];
		fInv[ 1 ] = Tv[ oT + ( k - 1 ) * st1 + k * st2 + 1 ];
		gInv[ 0 ] = t22R - t11R;
		gInv[ 1 ] = t22I - t11I;
		zlartg( fIn, 0, gIn, 0, cArr, 0, sArr, 0, rArr, 0 );

		cs = cArr[ 0 ];
		sn[ 0 ] = snv[ 0 ];
		sn[ 1 ] = snv[ 1 ];
		conjSn[ 0 ] = snv[ 0 ];
		conjSn[ 1 ] = -snv[ 1 ];

		// Apply rotation from the left: rows k, k+1, columns k+2..N
		if ( k + 2 <= N ) {
			zrot( N - k - 1, T, strideT2, offsetT + ( k - 1 ) * strideT1 + ( k + 1 ) * strideT2, T, strideT2, offsetT + k * strideT1 + ( k + 1 ) * strideT2, cs, sn );
		}

		// Apply rotation from the right: columns k, k+1, rows 1..k-1
		if ( k - 1 > 0 ) {
			zrot( k - 1, T, strideT1, offsetT + ( k - 1 ) * strideT2, T, strideT1, offsetT + k * strideT2, cs, conjSn );
		}

		// Swap diagonal elements: T(k,k) = T22, T(k+1,k+1) = T11
		Tv[ oT + ( k - 1 ) * st1 + ( k - 1 ) * st2 ] = t22R;
		Tv[ oT + ( k - 1 ) * st1 + ( k - 1 ) * st2 + 1 ] = t22I;
		Tv[ oT + k * st1 + k * st2 ] = t11R;
		Tv[ oT + k * st1 + k * st2 + 1 ] = t11I;

		// Update Q if needed
		if ( wantq ) {
			zrot( N, Q, strideQ1, offsetQ + ( k - 1 ) * strideQ2, Q, strideQ1, offsetQ + k * strideQ2, cs, conjSn );
		}
	}

	return 0;
}


// EXPORTS //

export default ztrexc;
