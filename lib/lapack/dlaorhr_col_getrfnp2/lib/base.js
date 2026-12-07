/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, camelcase */

// MODULES //

import dgemm from '../../../blas/dgemm/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dtrsm from '../../../blas/dtrsm/lib/base.js';
import dlamch from './../../dlamch/lib/base.js';
import { copysign } from '../../../util.js';


// VARIABLES //

const SFMIN = dlamch( 'safe-minimum' );


// MAIN //

/**
* Computes the modified LU factorization without pivoting of a real general M-by-N matrix `A` (recursive kernel).
*
* The factorization has the form `A - S = L * U` where `S` is an M-by-N
* diagonal sign matrix with diagonal `D`, `L` is M-by-N lower triangular
* with unit diagonal, and `U` is M-by-N upper triangular. The diagonal
* `D(i) = -sign(A(i,i))` is computed at each elimination step so that the
* pivot is at least one in absolute value, guaranteeing stability without
* row interchanges.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A`
* @param {NonNegativeInteger} N - number of columns of `A`
* @param {Float64Array} A - input/output matrix
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} D - output diagonal sign vector, length min(M,N)
* @param {integer} strideD - stride length for `D`
* @param {NonNegativeInteger} offsetD - starting index for `D`
* @returns {integer} status code (0 = success)
*/
function dlaorhr_col_getrfnp2( M, N, A, strideA1, strideA2, offsetA, D, strideD, offsetD ) {
	let a11, i;

	if ( M === 0 || N === 0 ) {
		return 0;
	}

	if ( M === 1 ) {
		// One row case (recursion termination)
		a11 = A[ offsetA ];

		// D(1) = -sign(A(1,1)), following the sign bit of A(1,1) (so -0 gives +1)
		D[ offsetD ] = -copysign( 1.0, a11 );

		// Construct row of U: A(1,1) := A(1,1) - D(1)
		A[ offsetA ] = a11 - D[ offsetD ];
		return 0;
	}
	if ( N === 1 ) {
		// One column case (recursion termination)
		a11 = A[ offsetA ];
		D[ offsetD ] = -copysign( 1.0, a11 );
		A[ offsetA ] = a11 - D[ offsetD ];
		a11 = A[ offsetA ];

		// Construct subdiagonal elements of L
		if ( Math.abs( a11 ) >= SFMIN ) {
			dscal( M - 1, 1.0 / a11, A, strideA1, offsetA + strideA1 );
		} else {
			for ( i = 1; i < M; i++ ) {
				A[ offsetA + ( i * strideA1 ) ] = A[ offsetA + ( i * strideA1 ) ] / a11;
			}
		}
		return 0;
	}

	// Divide the matrix into four submatrices
	const minMN = Math.min( M, N );
	const n1 = ( minMN / 2 ) | 0;
	const n2 = N - n1;

	// Factor B11 (n1 x n1), recursive call
	dlaorhr_col_getrfnp2( n1, n1, A, strideA1, strideA2, offsetA, D, strideD, offsetD );

	// Solve for B21: B21 := B21 * U11^-1 (upper triangular, non-unit)
	dtrsm( 'right', 'upper', 'no-transpose', 'non-unit', M - n1, n1, 1.0, A, strideA1, strideA2, offsetA, A, strideA1, strideA2, offsetA + ( n1 * strideA1 ) );

	// Solve for B12: B12 := L11^-1 * B12 (lower triangular, unit)
	dtrsm( 'left', 'lower', 'no-transpose', 'unit', n1, n2, 1.0, A, strideA1, strideA2, offsetA, A, strideA1, strideA2, offsetA + ( n1 * strideA2 ) );

	// Update B22 := B22 - B21 * B12 (Schur complement)
	dgemm( 'no-transpose', 'no-transpose', M - n1, n2, n1, -1.0, A, strideA1, strideA2, offsetA + ( n1 * strideA1 ), A, strideA1, strideA2, offsetA + ( n1 * strideA2 ), 1.0, A, strideA1, strideA2, offsetA + ( n1 * strideA1 ) + ( n1 * strideA2 ) );

	// Factor B22 ((M-n1) x n2), recursive call
	dlaorhr_col_getrfnp2( M - n1, n2, A, strideA1, strideA2, offsetA + ( n1 * strideA1 ) + ( n1 * strideA2 ), D, strideD, offsetD + ( n1 * strideD ) );

	return 0;
}


// EXPORTS //

export default dlaorhr_col_getrfnp2;
