/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var, camelcase */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret, copysign } from '../../../util.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';
import ztrsm from '../../../blas/ztrsm/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

const CDIV = new Float64Array( 2 );
const CONE = new Complex128( 1.0, 0.0 );
const CNEGONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)


// MAIN //

/**
* Computes the modified LU factorization without pivoting of a complex general M-by-N matrix `A` (recursive kernel).
*
* The factorization has the form `A - S = L*U`, where `S` is a diagonal sign
* matrix with diagonal `D(i) = -sign(Re(A(i,i)))` (value after `i-1` steps of
* Gaussian elimination), `L` is lower triangular with unit diagonal, and `U`
* is upper triangular. Because `|D(i,i)| = 1` by construction, the diagonal
* pivot is at least one in magnitude so no pivoting is required for stability.
*
* This is an auxiliary routine used by `zunhr_col` for Householder
* reconstruction. It is the recursive kernel called by the blocked driver
* `zlaunhr_col_getrfnp`, but is self-sufficient and may be called directly.
*
* @private
* @param {NonNegativeInteger} M - number of rows of matrix `A`
* @param {NonNegativeInteger} N - number of columns of matrix `A`
* @param {Complex128Array} A - input/output complex matrix (column-major)
* @param {integer} strideA1 - stride of the first dimension of `A` (complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (complex elements)
* @param {Complex128Array} D - output diagonal sign array (length `min(M,N)`); entries are `(+/-1, 0)`
* @param {integer} strideD - stride length for `D` (complex elements)
* @param {NonNegativeInteger} offsetD - starting index for `D` (complex elements)
* @returns {integer} status code (0 = success)
*/
function zlaunhr_col_getrfnp2( M, N, A, strideA1, strideA2, offsetA, D, strideD, offsetD ) {
	let sfmin, pivR, pivI, invR, invI, ib, i;

	if ( M === 0 || N === 0 ) {
		return 0;
	}

	const sa1 = strideA1;
	const sa2 = strideA2;

	const Av = reinterpret( A, 0 );
	const Dv = reinterpret( D, 0 );
	const oA = offsetA * 2;
	const oD = offsetD * 2;

	if ( M === 1 ) {
		// One row case (recursion termination).
		// D(0) = -sign(Re(A(0,0))), following the sign bit of Re(A(0,0)) (so -0 gives +1)
		Dv[ oD ] = -copysign( 1.0, Av[ oA ] );
		Dv[ oD + 1 ] = 0.0;

		// A(0,0) := A(0,0) - D(0); Im(D(0)) is +0, so Im(A(0,0)) is unchanged
		Av[ oA ] -= Dv[ oD ];
		return 0;
	}
	if ( N === 1 ) {
		// One column case (recursion termination).
		Dv[ oD ] = -copysign( 1.0, Av[ oA ] );
		Dv[ oD + 1 ] = 0.0;
		Av[ oA ] -= Dv[ oD ];

		// Construct subdiagonal elements of L by scaling column by 1/A(0,0).
		sfmin = dlamch( 'safe-minimum' );
		pivR = Av[ oA ];
		pivI = Av[ oA + 1 ];

		// CABS1 = |Re| + |Im|
		if ( Math.abs( pivR ) + Math.abs( pivI ) >= sfmin ) {
			// Compute CONE/A(0,0) with the central complex division, then scale with zscal.
			cmplx.divTo( CDIV, 0, 1.0, 0.0, pivR, pivI );
			invR = CDIV[ 0 ];
			invI = CDIV[ 1 ];
			SCALAR.re = invR;
			SCALAR.im = invI;
			zscal( M - 1, SCALAR, A, sa1, offsetA + sa1 );
		} else {
			// Pivot near underflow: divide element-by-element with robust divAt.
			for ( i = 1; i < M; i++ ) {
				ib = oA + ( ( i * sa1 ) * 2 );
				cmplx.divAt( Av, ib, Av, ib, Av, oA );
			}
		}
		return 0;
	}

	// General case: recursive split.
	const minMN = ( M < N ) ? M : N;
	const n1 = ( minMN / 2 ) | 0;
	const n2 = N - n1;

	// Factor B11 (n1 x n1).
	zlaunhr_col_getrfnp2( n1, n1, A, sa1, sa2, offsetA, D, strideD, offsetD );

	// Solve for B21:  B21 := B21 * U11^{-1}  (right / upper / no-transpose / non-unit).
	ztrsm( 'right', 'upper', 'no-transpose', 'non-unit', M - n1, n1, CONE, A, sa1, sa2, offsetA, A, sa1, sa2, offsetA + ( n1 * sa1 ) );

	// Solve for B12:  B12 := L11^{-1} * B12  (left / lower / no-transpose / unit).
	ztrsm( 'left', 'lower', 'no-transpose', 'unit', n1, n2, CONE, A, sa1, sa2, offsetA, A, sa1, sa2, offsetA + ( n1 * sa2 ) );

	// Update B22 := B22 - B21 * B12 (Schur complement).
	const ia = offsetA + ( n1 * sa1 ); // A(n1, 0)
	ib = offsetA + ( n1 * sa2 ); // A(0, n1)
	zgemm( 'no-transpose', 'no-transpose', M - n1, n2, n1, CNEGONE, A, sa1, sa2, ia, A, sa1, sa2, ib, CONE, A, sa1, sa2, offsetA + ( n1 * sa1 ) + ( n1 * sa2 ) );

	// Factor B22 (M-n1 x n2).
	zlaunhr_col_getrfnp2( M - n1, n2, A, sa1, sa2, offsetA + ( n1 * sa1 ) + ( n1 * sa2 ), D, strideD, offsetD + ( n1 * strideD ) );

	return 0;
}


// EXPORTS //

export default zlaunhr_col_getrfnp2;
