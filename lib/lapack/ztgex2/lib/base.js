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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { hypot, maxnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/index.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zlartg from '../../zlartg/lib/base.js';
import zlassq from '../../zlassq/lib/base.js';
import zrot from '../../zrot/lib/base.js';


// VARIABLES //

const TWENTY = 20.0;
const LDST = 2;

const f = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const g = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const s = new Complex128Array( 1 ); // scratch, zeroed where it was allocated
const cdum = new Complex128Array( 1 ); // scratch, zeroed where it was allocated

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const C_ZTGEX2 = new Float64Array( 1 );
const SZ_ARR = new Float64Array( 2 );
const SQ_ARR = new Float64Array( 2 );
const NEG_CONJ_SZ = new Float64Array( 2 );
const NEG_SQ = new Float64Array( 2 );
const CONJ_SQ = new Float64Array( 2 );


// FUNCTIONS //

/**
* Sets a complex value in a Complex128Array at the given offset.
*
* @private
* @param {Float64Array} v - reinterpreted Float64Array view
* @param {NonNegativeInteger} offset - Float64 index (i.e., 2*complex_offset)
* @param {number} re - real part
* @param {number} im - imaginary part
*/
function setAt( v, offset, re, im ) {
	v[ offset ] = re;
	v[ offset + 1 ] = im;
}

// Local workspace S(2,2), T(2,2), WORK(8), reused across calls: zeroed on every call
const S_LOCAL = new Complex128Array( 4 ); // LDST * LDST
const T_LOCAL = new Complex128Array( 4 );
const WORK_LOCAL = new Complex128Array( 8 );
const S_VIEW = reinterpret( S_LOCAL, 0 );
const T_VIEW = reinterpret( T_LOCAL, 0 );
const WORK_VIEW = reinterpret( WORK_LOCAL, 0 );


// MAIN //

/**
* Swaps adjacent diagonal 1-by-1 blocks in an upper triangular matrix pair.
* (A, B) by a unitary equivalence transformation.
*
* ## Notes
*
* -   j1 is 1-based, as in the reference.
*
* @private
* @param {boolean} wantq - whether to update the left transformation matrix Q
* @param {boolean} wantz - whether to update the right transformation matrix Z
* @param {NonNegativeInteger} N - order of the matrices A and B
* @param {Complex128Array} A - upper triangular matrix A
* @param {integer} strideA1 - stride of the first dimension of `A` (complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (complex elements)
* @param {Complex128Array} B - upper triangular matrix B
* @param {integer} strideB1 - stride of the first dimension of `B` (complex elements)
* @param {integer} strideB2 - stride of the second dimension of `B` (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for `B` (complex elements)
* @param {Complex128Array} Q - left transformation matrix
* @param {integer} strideQ1 - stride of the first dimension of `Q` (complex elements)
* @param {integer} strideQ2 - stride of the second dimension of `Q` (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for `Q` (complex elements)
* @param {Complex128Array} Z - right transformation matrix
* @param {integer} strideZ1 - stride of the first dimension of `Z` (complex elements)
* @param {integer} strideZ2 - stride of the second dimension of `Z` (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `Z` (complex elements)
* @param {integer} j1 - index of the first block to swap (1-based)
* @returns {integer} status code (0 = success, 1 = swap rejected)
*/
function ztgex2( wantq, wantz, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, Q, strideQ1, strideQ2, offsetQ, Z, strideZ1, strideZ2, offsetZ, j1 ) { // eslint-disable-line max-len, max-params
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let strong, scale, weak, sum, Sv, Tv, sa, sb, oa, ob, sv, ij, i;

	// J1 is 1-based, as in the reference; jb is its 0-based index
	const jb = j1 - 1;

	if ( N <= 1 ) {
		return 0;
	}

	const M = LDST;
	weak = false;
	strong = false;

	// Local workspace: S(2,2), T(2,2), WORK(8) -- all complex
	const S = S_LOCAL;
	const T = T_LOCAL;
	const WORK = WORK_LOCAL;

	Sv = S_VIEW;
	Tv = T_VIEW;
	Sv.fill( 0.0 );
	Tv.fill( 0.0 );
	WORK_VIEW.fill( 0.0 );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );

	// Scratch arrays for zlartg
	reinterpret( f, 0 ).fill( 0.0 );
	reinterpret( g, 0 ).fill( 0.0 );
	const c = C_ZTGEX2;
	reinterpret( s, 0 ).fill( 0.0 );
	reinterpret( cdum, 0 ).fill( 0.0 );

	// Float64Array(2) buffers for zrot sine arguments
	const szArr = SZ_ARR;
	const sqArr = SQ_ARR;
	const negConjSZ = NEG_CONJ_SZ;
	const negSQ = NEG_SQ;
	const conjSQ = CONJ_SQ;

	// Float64 strides for direct indexing into reinterpreted views
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;

	// Copy 2x2 diagonal blocks: S = A(jb:jb+1, jb:jb+1), T = B(jb:jb+1, jb:jb+1)
	zlacpy( 'all', M, M, A, strideA1, strideA2, offsetA + ( jb * strideA1 ) + ( jb * strideA2 ), S, 1, LDST, 0 );
	zlacpy( 'all', M, M, B, strideB1, strideB2, offsetB + ( jb * strideB1 ) + ( jb * strideB2 ), T, 1, LDST, 0 );

	// Compute norms of S and T
	const eps = dlamch( 'precision' );
	const smlnum = dlamch( 'safe-minimum' ) / eps;

	// Copy S and T into WORK: WORK(0:3) = S, WORK(4:7) = T (in complex elements)
	zlacpy( 'all', M, M, S, 1, LDST, 0, WORK, 1, M, 0 );
	zlacpy( 'all', M, M, T, 1, LDST, 0, WORK, 1, M, M * M );

	// sa = Frobenius norm of S
	scale = 0.0;
	sum = 1.0;
	scaleOut[ 0 ] = scale;
	sumsq[ 0 ] = sum;
	zlassq( M * M, WORK, 1, 0, scaleOut, sumsq );
	sa = scaleOut[ 0 ] * Math.sqrt( sumsq[ 0 ] );

	// sb = Frobenius norm of T
	scale = 0.0;
	sum = 1.0;
	scaleOut[ 0 ] = scale;
	sumsq[ 0 ] = sum;
	zlassq( M * M, WORK, 1, M * M, scaleOut, sumsq );
	sb = scaleOut[ 0 ] * Math.sqrt( sumsq[ 0 ] );

	// Thresholds for weak and strong stability tests
	const thresha = maxnum( TWENTY * eps * sa, smlnum );
	const threshb = maxnum( TWENTY * eps * sb, smlnum );

	// S and T are stored column-major with LDST=2:

	//   S(1,1)=Sv[0,1], S(2,1)=Sv[2,3], S(1,2)=Sv[4,5], S(2,2)=Sv[6,7]

	// f = S(2,2)*T(1,1) - T(2,2)*S(1,1)
	const fr = ( (Sv[6] * Tv[0]) - (Sv[7] * Tv[1]) ) - ( (Tv[6] * Sv[0]) - (Tv[7] * Sv[1]) );
	const fi = ( (Sv[6] * Tv[1]) + (Sv[7] * Tv[0]) ) - ( (Tv[6] * Sv[1]) + (Tv[7] * Sv[0]) );

	// g = S(2,2)*T(1,2) - T(2,2)*S(1,2)
	const gr = ( (Sv[6] * Tv[4]) - (Sv[7] * Tv[5]) ) - ( (Tv[6] * Sv[4]) - (Tv[7] * Sv[5]) );
	const gi = ( (Sv[6] * Tv[5]) + (Sv[7] * Tv[4]) ) - ( (Tv[6] * Sv[5]) + (Tv[7] * Sv[4]) );

	// sa = |S(2,2)| * |T(1,1)|, sb = |S(1,1)| * |T(2,2)|
	sa = hypot( Sv[6], Sv[7] ) * hypot( Tv[0], Tv[1] );
	sb = hypot( Sv[0], Sv[1] ) * hypot( Tv[6], Tv[7] );

	// Compute column rotation: zlartg(G, F, CZ, SZ, CDUM)
	sv = reinterpret( f, 0 );
	setAt( sv, 0, gr, gi );
	sv = reinterpret( g, 0 );
	setAt( sv, 0, fr, fi );
	zlartg( f, 0, g, 0, c, 0, s, 0, cdum, 0 );
	const cz = c[ 0 ];

	// SZ = -SZ
	sv = reinterpret( s, 0 );
	sv[ 0 ] = -sv[ 0 ];
	sv[ 1 ] = -sv[ 1 ];

	// Save SZ as Float64Array(2) for zrot: conj(SZ)
	szArr[ 0 ] = sv[ 0 ];
	szArr[ 1 ] = -sv[ 1 ]; // conjugate

	// -conj(SZ) for the strong test inverse rotation
	negConjSZ[ 0 ] = -szArr[ 0 ];
	negConjSZ[ 1 ] = -szArr[ 1 ];

	// Apply column rotation to S and T: ZROT(2, *(1,1), 1, *(1,2), 1, CZ, conj(SZ))
	zrot( 2, S, 1, 0, S, 1, LDST, cz, szArr );
	zrot( 2, T, 1, 0, T, 1, LDST, cz, szArr );

	// Refresh the views after zrot, which writes the same buffers
	Sv = reinterpret( S, 0 );
	Tv = reinterpret( T, 0 );

	// Compute row rotation: zlartg based on whichever has larger diagonal product
	if ( sa >= sb ) {
		// zlartg( S(1,1), S(2,1), CQ, SQ, CDUM )
		sv = reinterpret( f, 0 );
		setAt( sv, 0, Sv[ 0 ], Sv[ 1 ] );
		sv = reinterpret( g, 0 );
		setAt( sv, 0, Sv[ 2 ], Sv[ 3 ] );
	} else {
		// zlartg( T(1,1), T(2,1), CQ, SQ, CDUM )
		sv = reinterpret( f, 0 );
		setAt( sv, 0, Tv[ 0 ], Tv[ 1 ] );
		sv = reinterpret( g, 0 );
		setAt( sv, 0, Tv[ 2 ], Tv[ 3 ] );
	}
	zlartg( f, 0, g, 0, c, 0, s, 0, cdum, 0 );
	const cq = c[ 0 ];
	sv = reinterpret( s, 0 );
	sqArr[ 0 ] = sv[ 0 ];
	sqArr[ 1 ] = sv[ 1 ];

	// -SQ for the strong test inverse rotation
	negSQ[ 0 ] = -sqArr[ 0 ];
	negSQ[ 1 ] = -sqArr[ 1 ];

	// conj(SQ) for Q update
	conjSQ[ 0 ] = sqArr[ 0 ];
	conjSQ[ 1 ] = -sqArr[ 1 ];

	// Apply row rotation to S and T: ZROT(2, *(1,1), LDST, *(2,1), LDST, CQ, SQ)
	zrot( 2, S, LDST, 0, S, LDST, 1, cq, sqArr );
	zrot( 2, T, LDST, 0, T, LDST, 1, cq, sqArr );

	// Weak stability test: |S(2,1)| <= thresha && |T(2,1)| <= threshb
	Sv = reinterpret( S, 0 );
	Tv = reinterpret( T, 0 );
	weak = ( hypot( Sv[2], Sv[3] ) <= thresha ) &&
		( hypot( Tv[2], Tv[3] ) <= threshb );

	if ( !weak ) {
		return 1;
	}

	// Strong stability test (WANDS = .TRUE.)
	// Reconstruct original blocks from rotated ones and check residual
	zlacpy( 'all', M, M, S, 1, LDST, 0, WORK, 1, M, 0 );
	zlacpy( 'all', M, M, T, 1, LDST, 0, WORK, 1, M, M * M );

	// Undo column rotation: ZROT(2, WORK(*,1), 1, WORK(*,2), 1, CZ, -conj(SZ))
	zrot( 2, WORK, 1, 0, WORK, 1, LDST, cz, negConjSZ );
	zrot( 2, WORK, 1, M * M, WORK, 1, (M * M) + LDST, cz, negConjSZ );

	// Undo row rotation: ZROT(2, WORK(1,*), M, WORK(2,*), M, CQ, -SQ)
	zrot( 2, WORK, M, 0, WORK, M, 1, cq, negSQ );
	zrot( 2, WORK, M, M * M, WORK, M, (M * M) + 1, cq, negSQ );

	// Subtract original A and B blocks from the reconstructed ones
	const Wv = reinterpret( WORK, 0 );
	oa = ( offsetA + ( jb * strideA1 ) + ( jb * strideA2 ) ) * 2;
	ob = ( offsetB + ( jb * strideB1 ) + ( jb * strideB2 ) ) * 2;

	for ( i = 0; i < 2; i++ ) {
		// WORK(i,0) -= A(jb+i, jb)
		ij = 2 * i;
		Wv[ ij ] -= Av[ oa + ( i * sa1 ) ];
		Wv[ ij + 1 ] -= Av[ oa + ( i * sa1 ) + 1 ];

		// WORK(i,1) -= A(jb+i, jb+1)
		ij = 2 * ( LDST + i );
		Wv[ ij ] -= Av[ oa + ( i * sa1 ) + sa2 ];
		Wv[ ij + 1 ] -= Av[ oa + ( i * sa1 ) + sa2 + 1 ];

		// WORK(M*M+i,0) -= B(jb+i, jb)
		ij = 2 * ( (M * M) + i );
		Wv[ ij ] -= Bv[ ob + ( i * sb1 ) ];
		Wv[ ij + 1 ] -= Bv[ ob + ( i * sb1 ) + 1 ];

		// WORK(M*M+i,1) -= B(jb+i, jb+1)
		ij = 2 * ( (M * M) + LDST + i );
		Wv[ ij ] -= Bv[ ob + ( i * sb1 ) + sb2 ];
		Wv[ ij + 1 ] -= Bv[ ob + ( i * sb1 ) + sb2 + 1 ];
	}

	// Compute residual norms
	scale = 0.0;
	sum = 1.0;
	scaleOut[ 0 ] = scale;
	sumsq[ 0 ] = sum;
	zlassq( M * M, WORK, 1, 0, scaleOut, sumsq );
	sa = scaleOut[ 0 ] * Math.sqrt( sumsq[ 0 ] );

	scale = 0.0;
	sum = 1.0;
	scaleOut[ 0 ] = scale;
	sumsq[ 0 ] = sum;
	zlassq( M * M, WORK, 1, M * M, scaleOut, sumsq );
	sb = scaleOut[ 0 ] * Math.sqrt( sumsq[ 0 ] );

	strong = ( sa <= thresha ) && ( sb <= threshb );
	if ( !strong ) {
		return 1;
	}

	// Apply transformations to the full matrices
	// Fortran J1 is 1-based; our jb is 0-based. Fortran count J1+1 = jb+2.

	// Column rotation on A and B: ZROT(jb+2, A(1,jb), 1, A(1,jb+1), 1, CZ, conj(SZ))
	zrot( jb + 2, A, strideA1, offsetA + ( jb * strideA2 ), A, strideA1, offsetA + ( ( jb + 1 ) * strideA2 ), cz, szArr );
	zrot( jb + 2, B, strideB1, offsetB + ( jb * strideB2 ), B, strideB1, offsetB + ( ( jb + 1 ) * strideB2 ), cz, szArr );

	// Row rotation on A and B: ZROT(N-jb, A(jb,jb), strideA2, A(jb+1,jb), strideA2, CQ, SQ)

	// Fortran count N-J1+1 with 1-based J1=jb+1 gives N-jb
	zrot( N - jb, A, strideA2, offsetA + ( jb * strideA1 ) + ( jb * strideA2 ), A, strideA2, offsetA + ( ( jb + 1 ) * strideA1 ) + ( jb * strideA2 ), cq, sqArr );
	zrot( N - jb, B, strideB2, offsetB + ( jb * strideB1 ) + ( jb * strideB2 ), B, strideB2, offsetB + ( ( jb + 1 ) * strideB1 ) + ( jb * strideB2 ), cq, sqArr );

	// Zero out the sub-diagonal entries: A(jb+1, jb) = 0, B(jb+1, jb) = 0
	oa = ( offsetA + ( ( jb + 1 ) * strideA1 ) + ( jb * strideA2 ) ) * 2;
	Av[ oa ] = 0.0;
	Av[ oa + 1 ] = 0.0;

	ob = ( offsetB + ( ( jb + 1 ) * strideB1 ) + ( jb * strideB2 ) ) * 2;
	Bv[ ob ] = 0.0;
	Bv[ ob + 1 ] = 0.0;

	// Update Z if requested: ZROT(N, Z(1,jb), 1, Z(1,jb+1), 1, CZ, conj(SZ))
	if ( wantz ) {
		zrot( N, Z, strideZ1, offsetZ + ( jb * strideZ2 ), Z, strideZ1, offsetZ + ( ( jb + 1 ) * strideZ2 ), cz, szArr );
	}

	// Update Q if requested: ZROT(N, Q(1,jb), 1, Q(1,jb+1), 1, CQ, conj(SQ))
	if ( wantq ) {
		zrot( N, Q, strideQ1, offsetQ + ( jb * strideQ2 ), Q, strideQ1, offsetQ + ( ( jb + 1 ) * strideQ2 ), cq, conjSQ );
	}

	return 0;
}


// EXPORTS //

export default ztgex2;
