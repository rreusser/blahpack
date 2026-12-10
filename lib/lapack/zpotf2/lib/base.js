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
import { reinterpret } from '../../../util.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zlacgv from '../../zlacgv/lib/base.js';


// VARIABLES //

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const CONE = new Complex128( 1.0, 0.0 );
const CMONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)


// MAIN //

/**
* Computes the Cholesky factorization of a complex Hermitian positive definite
* matrix A using the unblocked algorithm (Level 2 BLAS).
*
* The factorization has the form:
* `A = U^H*U`,  if uplo = 'upper', or
* A = L*L^H,  if uplo = 'lower',
* where U is upper triangular and L is lower triangular.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether upper or lower triangle is stored (`'upper'` or `'lower'`)
* @param {NonNegativeInteger} N - order of matrix A
* @param {Complex128Array} A - input/output Hermitian matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @returns {integer} info - 0 if successful, k>0 if the leading minor of order k is not positive definite
*/
function zpotf2( uplo, N, A, strideA1, strideA2, offsetA ) {
	let ajj, da, j;

	if ( N === 0 ) {
		return 0;
	}

	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;

	if ( uplo === 'upper' ) {
		// Compute the Cholesky factorization A = U^H * U.
		for ( j = 0; j < N; j++ ) {
			// Compute U(j,j) and test for non-positive-definiteness.
			// AJJ = DBLE(A(J,J)) - DBLE(ZDOTC(J-1, A(1,J), 1, A(1,J), 1))
			da = oA + (j * sa1) + (j * sa2);
			zdotcAssign( j, A, strideA1, offsetA + (j * strideA2), A, strideA1, offsetA + (j * strideA2), DOT, 0 );
			ajj = Av[ da ] - DOT[ 0 ];

			if ( ajj <= 0.0 || ajj !== ajj ) {
				Av[ da ] = ajj;
				Av[ da + 1 ] = 0.0;
				return j + 1;
			}
			ajj = Math.sqrt( ajj );
			Av[ da ] = ajj;
			Av[ da + 1 ] = 0.0;

			// Compute elements j+1:N-1 of row j.
			if ( j < N - 1 ) {
				// ZLACGV(J-1, A(1,J), 1)
				zlacgv( j, A, strideA1, offsetA + (j * strideA2) );

				// ZGEMV('Transpose', J-1, N-J, -CONE, A(1,J+1), LDA, A(1,J), 1, CONE, A(J,J+1), LDA)
				zgemv( 'transpose', j, N - j - 1, CMONE,
					A, strideA1, strideA2, offsetA + (( j + 1 ) * strideA2),
					A, strideA1, offsetA + (j * strideA2),
					CONE,
					A, strideA2, offsetA + (j * strideA1) + (( j + 1 ) * strideA2)
				);

				// ZLACGV(J-1, A(1,J), 1) -- undo conjugation
				zlacgv( j, A, strideA1, offsetA + (j * strideA2) );

				// ZDSCAL(N-J, 1/AJJ, A(J,J+1), LDA)
				zdscal( N - j - 1, 1.0 / ajj,
					A, strideA2, offsetA + (j * strideA1) + (( j + 1 ) * strideA2)
				);
			}
		}
	} else {
		// Compute the Cholesky factorization A = L * L^H.
		for ( j = 0; j < N; j++ ) {
			// Compute L(j,j) and test for non-positive-definiteness.
			// AJJ = DBLE(A(J,J)) - DBLE(ZDOTC(J-1, A(J,1), LDA, A(J,1), LDA))
			da = oA + (j * sa1) + (j * sa2);
			zdotcAssign( j, A, strideA2, offsetA + (j * strideA1), A, strideA2, offsetA + (j * strideA1), DOT, 0 );
			ajj = Av[ da ] - DOT[ 0 ];

			if ( ajj <= 0.0 || ajj !== ajj ) {
				Av[ da ] = ajj;
				Av[ da + 1 ] = 0.0;
				return j + 1;
			}
			ajj = Math.sqrt( ajj );
			Av[ da ] = ajj;
			Av[ da + 1 ] = 0.0;

			// Compute elements j+1:N-1 of column j.
			if ( j < N - 1 ) {
				// ZLACGV(J-1, A(J,1), LDA)
				zlacgv( j, A, strideA2, offsetA + (j * strideA1) );

				// ZGEMV('No transpose', N-J, J-1, -CONE, A(J+1,1), LDA, A(J,1), LDA, CONE, A(J+1,J), 1)
				zgemv( 'no-transpose', N - j - 1, j, CMONE,
					A, strideA1, strideA2, offsetA + (( j + 1 ) * strideA1),
					A, strideA2, offsetA + (j * strideA1),
					CONE,
					A, strideA1, offsetA + (( j + 1 ) * strideA1) + (j * strideA2)
				);

				// ZLACGV(J-1, A(J,1), LDA) -- undo conjugation
				zlacgv( j, A, strideA2, offsetA + (j * strideA1) );

				// ZDSCAL(N-J, 1/AJJ, A(J+1,J), 1)
				zdscal( N - j - 1, 1.0 / ajj,
					A, strideA1, offsetA + (( j + 1 ) * strideA1) + (j * strideA2)
				);
			}
		}
	}
	return 0;
}


// EXPORTS //

export default zpotf2;
