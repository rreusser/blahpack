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

import { reinterpret } from '../../../util.js';
import ztpmv from '../../../blas/ztpmv/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

// Scratch buffer for complex division: [0..1]=numerator(1,0), [2..3]=denominator, [4..5]=result
const scratch = new Float64Array( 6 );

scratch[ 0 ] = 1.0;
scratch[ 1 ] = 0.0;


// MAIN //

/**
* Computes the inverse of a complex upper or lower triangular matrix in packed storage.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the matrix is upper or lower triangular (`'upper'` or `'lower'`)
* @param {DiagonalType} diag - specifies whether the matrix is unit triangular (`'unit'` or `'non-unit'`)
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} AP - packed triangular matrix (complex-element strides)
* @param {integer} strideAP - stride length for `AP` (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (in complex elements)
* @returns {integer} info - 0 if successful, k if `AP[k-1,k-1]` is zero (1-based)
*/
function ztptri( uplo, diag, N, AP, strideAP, offsetAP ) {
	let jclast = NaN, ajjR, ajjI, jj, jc, e, j;

	if ( N === 0 ) {
		return 0;
	}

	const upper = ( uplo === 'upper' );
	const nounit = ( diag === 'non-unit' );
	const APv = reinterpret( AP, 0 );

	// `jc`/`jj`/`jclast` are PURE 0-based packed linear indices; every physical
	// access scales by stride: element index = `offset + idx*stride` (NOT
	// `offset + idx` — see the zpptri/ztptri packed-stride LEARNINGS entry).

	// Check for singularity...
	if ( nounit ) {
		if ( upper ) {
			// Upper packed diag positions (pure packed): 0, 2, 5, 9, ...
			// Fortran: JJ=0; DO j=1,N: JJ=JJ+j; check AP(JJ)
			jj = -1;
			for ( j = 1; j <= N; j++ ) {
				jj += j;
				e = ( offsetAP + ( jj * strideAP ) ) * 2;
				if ( APv[ e ] === 0.0 && APv[ e + 1 ] === 0.0 ) {
					return j; // 1-based index
				}
			}
		} else {
			// Lower packed diag positions (pure packed): 0, N, 2*N-1, ...
			// Fortran: JJ=1; DO j=1,N: check AP(JJ); JJ=JJ+N-j+1
			jj = 0;
			for ( j = 1; j <= N; j++ ) {
				e = ( offsetAP + ( jj * strideAP ) ) * 2;
				if ( APv[ e ] === 0.0 && APv[ e + 1 ] === 0.0 ) {
					return j; // 1-based index
				}
				jj += ( N - j + 1 );
			}
		}
	}

	if ( upper ) {
		// Compute inverse of upper triangular matrix in packed storage
		jc = 0; // pure packed start of column j
		for ( j = 0; j < N; j++ ) {
			e = offsetAP + ( ( jc + j ) * strideAP ); // diagonal element index
			jj = e * 2;
			if ( nounit ) {
				// AP(jc+j) = ONE / AP(jc+j) — use cmplx.divAt for numerical safety
				scratch[ 2 ] = APv[ jj ];
				scratch[ 3 ] = APv[ jj + 1 ];
				cmplx.divAt( APv, jj, scratch, 0, scratch, 2 );

				// Ajj = -AP(jc+j)
				ajjR = -APv[ jj ];
				ajjI = -APv[ jj + 1 ];
			} else {
				ajjR = -1.0;
				ajjI = -0.0; // AJJ = -ONE with the complex ONE = (1, 0): (-1, -0)
			}

			// Compute elements 0:j-1 of j-th column:
			// AP(jc:jc+j-1) = A(0:j-1, 0:j-1) * AP(jc:jc+j-1)
			ztpmv( 'upper', 'no-transpose', diag, j, AP, strideAP, offsetAP, AP, strideAP, offsetAP + ( jc * strideAP ) );

			// Scale by ajj: AP(jc:jc+j-1) *= ajj
			SCALAR.re = ajjR;
			SCALAR.im = ajjI;
			zscal( j, SCALAR, AP, strideAP, offsetAP + ( jc * strideAP ) );

			jc += j + 1;
		}
	} else {
		// Compute inverse of lower triangular matrix in packed storage
		// jc = pure packed index of the diagonal element of column j.
		// Last column diagonal (pure packed) is at N*(N+1)/2 - 1.
		jc = ( ( N * ( N + 1 ) ) / 2 ) - 1;
		for ( j = N - 1; j >= 0; j-- ) {
			e = offsetAP + ( jc * strideAP );
			jj = e * 2;
			if ( nounit ) {
				// AP(jc) = ONE / AP(jc) — use cmplx.divAt for numerical safety
				scratch[ 2 ] = APv[ jj ];
				scratch[ 3 ] = APv[ jj + 1 ];
				cmplx.divAt( APv, jj, scratch, 0, scratch, 2 );

				// Ajj = -AP(jc)
				ajjR = -APv[ jj ];
				ajjI = -APv[ jj + 1 ];
			} else {
				ajjR = -1.0;
				ajjI = -0.0; // AJJ = -ONE with the complex ONE = (1, 0): (-1, -0)
			}
			if ( j < N - 1 ) {
				// Compute elements j+1:N-1 of j-th column:
				// AP(jc+1:jc+N-j-1) = A(j+1:N-1, j+1:N-1) * AP(jc+1:jc+N-j-1)
				ztpmv( 'lower', 'no-transpose', diag, N - j - 1, AP, strideAP, offsetAP + ( jclast * strideAP ), AP, strideAP, offsetAP + ( ( jc + 1 ) * strideAP ) );

				// Scale by ajj: AP(jc+1:jc+N-j-1) *= ajj
				SCALAR.re = ajjR;
				SCALAR.im = ajjI;
				zscal( N - j - 1, SCALAR, AP, strideAP, offsetAP + ( ( jc + 1 ) * strideAP ) );
			}
			jclast = jc;

			// Diagonal of column j-1 is (N - j + 1) positions before current jc,
			// because column j-1 has (N - (j-1)) = (N - j + 1) elements.
			jc -= ( N - j + 1 );
		}
	}
	return 0;
}


// EXPORTS //

export default ztptri;
