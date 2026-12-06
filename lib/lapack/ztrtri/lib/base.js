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
import ztrti2 from '../../ztrti2/lib/base.js';
import ztrmm from '../../../blas/ztrmm/lib/base.js';
import ztrsm from '../../../blas/ztrsm/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const CONE = new Complex128( 1.0, 0.0 );
// the reference's -ONE, ONE = (1, 0) complex: negating it gives (-1, -0)
const CNEGONE = new Complex128( -1.0, -0.0 );


// MAIN //

/**
* Computes the inverse of a complex upper or lower triangular matrix.
*
* Uses a blocked algorithm (Level 3 BLAS) for large matrices and
* falls back to the unblocked algorithm (ztrti2) for small matrices.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - input/output triangular matrix (overwritten with inverse)
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @returns {integer} info - 0 if successful, k>0 if A(k,k) is zero
*/
function ztrtri( uplo, diag, N, A, strideA1, strideA2, offsetA ) {
	let nb, Av, nn, jb, ia, j;

	if ( N === 0 ) {
		return 0;
	}

	const upper = ( uplo === 'upper' );
	const nounit = ( diag === 'non-unit' );
	const sa1 = strideA1;
	const sa2 = strideA2;

	// Check for singularity if non-unit diagonal
	if ( nounit ) {
		Av = reinterpret( A, 0 );
		for ( j = 0; j < N; j++ ) {
			ia = ( offsetA + (j * sa1) + (j * sa2) ) * 2;
			if ( Av[ ia ] === 0.0 && Av[ ia + 1 ] === 0.0 ) {
				return j + 1;
			}
		}
	}

	// OPTS is the reference's `UPLO // DIAG` (`'upper'`/`'lower'` -> U/L, `'non-unit'`/`'unit'` -> N/U):
	nb = ilaenv( 1, 'ZTRTRI', uplo.charAt( 0 ).toUpperCase() + diag.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );

	// Use unblocked code for small matrices or when nb >= N
	if ( nb <= 1 || nb >= N ) {
		return ztrti2( uplo, diag, N, A, sa1, sa2, offsetA );
	}

	// Blocked algorithm
	if ( upper ) {
		// Compute inverse of upper triangular matrix
		for ( j = 0; j < N; j += nb ) {
			jb = Math.min( nb, N - j );

			// Compute rows 0:j-1 of current block column
			ztrmm( 'left', 'upper', 'no-transpose', diag, j, jb, CONE,
				A, sa1, sa2, offsetA,
				A, sa1, sa2, offsetA + (j * sa2) );
			ztrsm( 'right', 'upper', 'no-transpose', diag, j, jb, CNEGONE,
				A, sa1, sa2, offsetA + (j * sa1) + (j * sa2),
				A, sa1, sa2, offsetA + (j * sa2) );

			// Compute inverse of current diagonal block
			ztrti2( 'upper', diag, jb,
				A, sa1, sa2, offsetA + (j * sa1) + (j * sa2) );
		}
	} else {
		// Compute inverse of lower triangular matrix
		nn = Math.floor( ( N - 1 ) / nb ) * nb;
		for ( j = nn; j >= 0; j -= nb ) {
			jb = Math.min( nb, N - j );
			if ( j + jb < N ) {
				// Compute rows j+jb:N-1 of current block column
				ztrmm( 'left', 'lower', 'no-transpose', diag, N - j - jb, jb, CONE,
					A, sa1, sa2, offsetA + (( j + jb ) * sa1) + (( j + jb ) * sa2),
					A, sa1, sa2, offsetA + (( j + jb ) * sa1) + (j * sa2) );
				ztrsm( 'right', 'lower', 'no-transpose', diag, N - j - jb, jb, CNEGONE,
					A, sa1, sa2, offsetA + (j * sa1) + (j * sa2),
					A, sa1, sa2, offsetA + (( j + jb ) * sa1) + (j * sa2) );
			}

			// Compute inverse of current diagonal block
			ztrti2( 'lower', diag, jb,
				A, sa1, sa2, offsetA + (j * sa1) + (j * sa2) );
		}
	}
	return 0;
}


// EXPORTS //

export default ztrtri;
