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

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zpotrf2 from '../../zpotrf2/lib/base.js';
import zherk from '../../../blas/zherk/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';
import ztrsm from '../../../blas/ztrsm/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const CONE = new Complex128( 1.0, 0.0 );
const MCONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)


// MAIN //

/**
* Computes the Cholesky factorization of a complex Hermitian positive definite.
* matrix A using a blocked algorithm.
*
* The factorization has the form:
* `A = U^H*U`,  if uplo = 'upper', or
* A = L*L^H,  if uplo = 'lower',
* where U is upper triangular and L is lower triangular.
*
* This is the blocked version of the algorithm, calling Level 3 BLAS.
* For small matrices (N <= NB), it delegates to zpotrf2.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of matrix A
* @param {Complex128Array} A - input/output Hermitian positive definite matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (in complex elements)
* @returns {integer} info - 0 if successful, k>0 if the leading minor of order k is not positive definite
*/
function zpotrf( uplo, N, A, strideA1, strideA2, offsetA ) {
	let nb, info, jb, j;

	const upper = ( uplo === 'upper' );

	if ( N === 0 ) {
		return 0;
	}

	const sa1 = strideA1;
	const sa2 = strideA2;

	// OPTS is the reference's `UPLO` letter (`'upper'` -> U, `'lower'` -> L):
	nb = ilaenv( 1, 'ZPOTRF', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );

	// Use unblocked code for small matrices or block size >= N
	if ( nb <= 1 || nb >= N ) {
		return zpotrf2( uplo, N, A, sa1, sa2, offsetA );
	}

	if ( upper ) {
		// Compute the Cholesky factorization A = U^H * U
		for ( j = 0; j < N; j += nb ) {
			// Update and factorize the current diagonal block
			jb = Math.min( nb, N - j );

			zherk( 'upper', 'conjugate-transpose', jb, j, -1.0,
				A, sa1, sa2, offsetA + (j * sa2),
				1.0,
				A, sa1, sa2, offsetA + (j * sa1) + (j * sa2)
			);
			info = zpotrf2( 'upper', jb, A, sa1, sa2, offsetA + (j * sa1) + (j * sa2) );
			if ( info !== 0 ) {
				return info + j;
			}
			if ( j + jb < N ) {
				// Update the off-diagonal block
				zgemm( 'conjugate-transpose', 'no-transpose', jb, N - j - jb, j, MCONE,
					A, sa1, sa2, offsetA + (j * sa2),
					A, sa1, sa2, offsetA + (( j + jb ) * sa2),
					CONE,
					A, sa1, sa2, offsetA + (j * sa1) + (( j + jb ) * sa2)
				);
				ztrsm( 'left', 'upper', 'conjugate-transpose', 'non-unit', jb, N - j - jb, CONE,
					A, sa1, sa2, offsetA + (j * sa1) + (j * sa2),
					A, sa1, sa2, offsetA + (j * sa1) + (( j + jb ) * sa2)
				);
			}
		}
	} else {
		// Compute the Cholesky factorization A = L * L^H
		for ( j = 0; j < N; j += nb ) {
			// Update and factorize the current diagonal block
			jb = Math.min( nb, N - j );

			zherk( 'lower', 'no-transpose', jb, j, -1.0,
				A, sa1, sa2, offsetA + (j * sa1),
				1.0,
				A, sa1, sa2, offsetA + (j * sa1) + (j * sa2)
			);
			info = zpotrf2( 'lower', jb, A, sa1, sa2, offsetA + (j * sa1) + (j * sa2) );
			if ( info !== 0 ) {
				return info + j;
			}
			if ( j + jb < N ) {
				// Update the off-diagonal block
				zgemm( 'no-transpose', 'conjugate-transpose', N - j - jb, jb, j, MCONE,
					A, sa1, sa2, offsetA + (( j + jb ) * sa1),
					A, sa1, sa2, offsetA + (j * sa1),
					CONE,
					A, sa1, sa2, offsetA + (( j + jb ) * sa1) + (j * sa2)
				);
				ztrsm( 'right', 'lower', 'conjugate-transpose', 'non-unit', N - j - jb, jb, CONE,
					A, sa1, sa2, offsetA + (j * sa1) + (j * sa2),
					A, sa1, sa2, offsetA + (( j + jb ) * sa1) + (j * sa2)
				);
			}
		}
	}
	return 0;
}


// EXPORTS //

export default zpotrf;
