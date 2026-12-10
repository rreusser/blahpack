/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { reinterpret } from '../../../util.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zlacgv from '../../zlacgv/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };
const ALPHA = { 're': 0.0, 'im': 0.0 }; // alpha

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );


// MAIN //

/**
* Computes the product of a complex upper or lower triangular matrix with its
* conjugate transpose (unblocked algorithm).
*
* If UPLO = 'U', computes `U*U^H` (upper triangle of result stored in A).
* If UPLO = 'L', computes L^H*L (lower triangle of result stored in A).
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the triangular matrix
* @param {Complex128Array} A - input/output triangular matrix (overwritten with result)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @returns {integer} info - 0 if successful
*/
function zlauu2( uplo, N, A, strideA1, strideA2, offsetA ) {
	let dotR, aii, ia, i;

	if ( N === 0 ) {
		return 0;
	}

	const upper = ( uplo === 'upper' );
	const sa1 = strideA1;
	const sa2 = strideA2;

	// Float64 view for direct element access
	const Av = reinterpret( A, 0 );

	if ( upper ) {
		// Compute U * U^H
		for ( i = 0; i < N; i++ ) {
			// aii = real part of A(i,i)
			ia = 2 * ( offsetA + (i * sa1) + (i * sa2) );
			aii = Av[ ia ];

			if ( i < N - 1 ) {
				// A(i,i) = aii*aii + DBLE( ZDOTC( N-i-1, A(i,i+1), LDA, A(i,i+1), LDA ) )
				// Zdotc returns Complex128, we need real part
				zdotcAssign( N - i - 1,
					A, sa2, offsetA + (i * sa1) + (( i + 1 ) * sa2),
					A, sa2, offsetA + (i * sa1) + (( i + 1 ) * sa2), DOT, 0 );
				dotR = DOT[ 0 ];
				Av[ ia ] = (aii * aii) + dotR;
				Av[ ia + 1 ] = 0.0;

				// Conjugate A(i, i+1:N-1) before ZGEMV
				zlacgv( N - i - 1, A, sa2, offsetA + (i * sa1) + (( i + 1 ) * sa2) );

				// ZGEMV('N', i, N-i-1, ONE, A(0,i+1), LDA, A(i,i+1), LDA, CMPLX(aii), A(0,i), 1)
				ALPHA.re = aii;
				ALPHA.im = 0.0;
				SCALAR.re = 1.0;
				SCALAR.im = 0.0;
				zgemv(
					'no-transpose', i, N - i - 1,
					SCALAR,
					A, sa1, sa2, offsetA + (( i + 1 ) * sa2),        // A(:, i+1)
					A, sa2, offsetA + (i * sa1) + (( i + 1 ) * sa2),   // A(i, i+1:) stride=sa2
					ALPHA,
					A, sa1, offsetA + (i * sa2)                       // A(:, i) stride=sa1
				);

				// Unconjugate A(i, i+1:N-1)
				zlacgv( N - i - 1, A, sa2, offsetA + (i * sa1) + (( i + 1 ) * sa2) );
			} else {
				// Last column: just scale A(:,N-1) by aii
				zdscal( N, aii, A, sa1, offsetA + (i * sa2) );
			}
		}
	} else {
		// Compute L^H * L
		for ( i = 0; i < N; i++ ) {
			// aii = real part of A(i,i)
			ia = 2 * ( offsetA + (i * sa1) + (i * sa2) );
			aii = Av[ ia ];

			if ( i < N - 1 ) {
				// A(i,i) = aii*aii + DBLE( ZDOTC( N-i-1, A(i+1,i), 1, A(i+1,i), 1 ) )
				zdotcAssign( N - i - 1,
					A, sa1, offsetA + (( i + 1 ) * sa1) + (i * sa2),
					A, sa1, offsetA + (( i + 1 ) * sa1) + (i * sa2), DOT, 0 );
				dotR = DOT[ 0 ];
				Av[ ia ] = (aii * aii) + dotR;
				Av[ ia + 1 ] = 0.0;

				// Conjugate A(i, 0:i-1) before ZGEMV
				zlacgv( i, A, sa2, offsetA + (i * sa1) );

				// ZGEMV('C', N-i-1, i, ONE, A(i+1,0), LDA, A(i+1,i), 1, CMPLX(aii), A(i,0), LDA)
				ALPHA.re = aii;
				ALPHA.im = 0.0;
				SCALAR.re = 1.0;
				SCALAR.im = 0.0;
				zgemv(
					'conjugate-transpose', N - i - 1, i,
					SCALAR,
					A, sa1, sa2, offsetA + (( i + 1 ) * sa1),        // A(i+1, :)
					A, sa1, offsetA + (( i + 1 ) * sa1) + (i * sa2),   // A(i+1:, i) stride=sa1
					ALPHA,
					A, sa2, offsetA + (i * sa1)                       // A(i, :) stride=sa2
				);

				// Unconjugate A(i, 0:i-1)
				zlacgv( i, A, sa2, offsetA + (i * sa1) );
			} else {
				// Last row: just scale A(N-1,:) by aii
				zdscal( N, aii, A, sa2, offsetA + (i * sa1) );
			}
		}
	}
	return 0;
}


// EXPORTS //

export default zlauu2;
