/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhetd2 from '../../zhetd2/lib/base.js';
import zlatrd from '../../zlatrd/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import zher2k from '../../../blas/zher2k/lib/base.js';


// VARIABLES //

const CNONE = new Complex128( -1.0, -0.0 ); // the reference's -CONE: negating (1, 0) gives (-1, -0)


// MAIN //

/**
* Reduces a complex Hermitian matrix A to real symmetric tridiagonal form T.
* by a unitary similarity transformation: `Q__H*A*Q = T`.
*
* Uses the blocked algorithm: reduces NB columns at a time using zlatrd
* (panel factorization) and zher2k (trailing matrix update), then finishes
* the remaining block with zhetd2 (unblocked).
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} A - input/output Hermitian matrix (complex-element strides)
* @param {integer} strideA1 - stride of first dimension of A (complex elements)
* @param {integer} strideA2 - stride of second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Float64Array} d - output diagonal elements of T (length N)
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - starting index for d
* @param {Float64Array} e - output off-diagonal elements of T (length N-1)
* @param {integer} strideE - stride for e
* @param {NonNegativeInteger} offsetE - starting index for e
* @param {Complex128Array} TAU - output scalar factors of reflectors (length N-1)
* @param {integer} strideTAU - stride for TAU (complex elements)
* @param {NonNegativeInteger} offsetTAU - starting index for TAU (complex elements)
* @param {Complex128Array} WORK - workspace (length >= 1; length >= N*NB for the full blocked algorithm, with NB from `ilaenv`)
* @param {integer} strideWork - stride length for `WORK` (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for `WORK` (complex elements)
* @returns {integer} info (0 = success)
*/
function zhetrd( uplo, N, A, strideA1, strideA2, offsetA, d, strideD, offsetD, e, strideE, offsetE, TAU, strideTAU, offsetTAU, WORK, strideWork, offsetWork ) {
	let nbmin;
	let lwork;
	let opts;
	let nb, nx, kk, ai, i, j;

	// Quick return if possible:
	if ( N === 0 ) {
		return 0;
	}

	const sa1 = strideA1;
	const sa2 = strideA2;
	const ldwork = N;

	// Determine the block size:
	opts = uplo.charAt( 0 ).toUpperCase();
	nb = ilaenv( 1, 'ZHETRD', opts, N, -1, -1, -1 );
	nx = N;
	if ( nb > 1 && nb < N ) {
		// Determine when to cross over from blocked to unblocked code (the last block is always handled by unblocked code):
		nx = Math.max( nb, ilaenv( 3, 'ZHETRD', opts, N, -1, -1, -1 ) );
		if ( nx < N ) {
			// As in the reference, shrink the block size to fit the caller's WORK (an LDWORK-by-NB matrix W used by zlatrd); below NBMIN, use unblocked code throughout:
			lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
			if ( lwork < ldwork * nb ) {
				nb = Math.max( Math.floor( lwork / ldwork ), 1 );
				nbmin = ilaenv( 2, 'ZHETRD', opts, N, -1, -1, -1 );
				if ( nb < nbmin ) {
					nx = N;
				}
			}
		} else {
			nx = N;
		}
	} else {
		nb = 1;
	}
	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;

	if ( uplo === 'upper' ) {
		// Reduce the upper triangle of A.
		kk = N - ( Math.floor( ( N - nx + nb - 1 ) / nb ) * nb );

		// Fortran: DO I = N-NB+1, KK+1, -NB (1-based)

		// 0-based: i from N-nb down to kk, stepping by -nb
		for ( i = N - nb; i >= kk; i -= nb ) {
			// Reduce columns i:i+nb-1 to tridiagonal form
			zlatrd(
				uplo, i + nb, nb,
				A, sa1, sa2, offsetA,
				e, strideE, offsetE,
				TAU, strideTAU, offsetTAU,
				WORK, strideWork, ldwork * strideWork, offsetWork
			);

			// Update the unreduced submatrix A(0:i-1, 0:i-1)
			zher2k(
				uplo, 'no-transpose', i, nb, CNONE,
				A, sa1, sa2, offsetA + (i * sa2),
				WORK, strideWork, ldwork * strideWork, offsetWork,
				1.0,
				A, sa1, sa2, offsetA
			);

			// Copy superdiagonal elements back into A, and diagonal to D
			for ( j = i; j < i + nb; j++ ) {
				// A(j-1, j) = e[j-1]
				ai = oA + (( j - 1 ) * (sa1 * 2)) + ((j * sa2) * 2);
				Av[ ai ] = e[ offsetE + (( j - 1 ) * strideE) ];
				Av[ ai + 1 ] = 0.0;

				// d[j] = real(A(j, j))
				ai = oA + ((j * sa1) * 2) + ((j * sa2) * 2);
				d[ offsetD + (j * strideD) ] = Av[ ai ];
			}
		}

		// Use unblocked code for remaining columns
		zhetd2( uplo, kk, A, sa1, sa2, offsetA, d, strideD, offsetD, e, strideE, offsetE, TAU, strideTAU, offsetTAU );
	} else {
		// Reduce the lower triangle of A.
		i = 0;
		while ( i <= N - nx - 1 ) {
			// Reduce columns i:i+nb-1
			zlatrd(
				uplo, N - i, nb,
				A, sa1, sa2, offsetA + (i * sa1) + (i * sa2),
				e, strideE, offsetE + (i * strideE),
				TAU, strideTAU, offsetTAU + (i * strideTAU),
				WORK, strideWork, ldwork * strideWork, offsetWork
			);

			// Update the unreduced submatrix
			zher2k(
				uplo, 'no-transpose', N - i - nb, nb, CNONE,
				A, sa1, sa2, offsetA + (( i + nb ) * sa1) + (i * sa2),
				WORK, strideWork, ldwork * strideWork, offsetWork + ( nb * strideWork ),
				1.0,
				A, sa1, sa2, offsetA + (( i + nb ) * sa1) + (( i + nb ) * sa2)
			);

			// Copy subdiagonal elements and diagonal
			for ( j = i; j < i + nb; j++ ) {
				// A(j+1, j) = e[j]
				ai = oA + (( j + 1 ) * (sa1 * 2)) + ((j * sa2) * 2);
				Av[ ai ] = e[ offsetE + (j * strideE) ];
				Av[ ai + 1 ] = 0.0;

				// d[j] = real(A(j, j))
				ai = oA + ((j * sa1) * 2) + ((j * sa2) * 2);
				d[ offsetD + (j * strideD) ] = Av[ ai ];
			}

			i += nb;
		}

		// Use unblocked code for remaining
		zhetd2(
			uplo, N - i,
			A, sa1, sa2, offsetA + (i * sa1) + (i * sa2),
			d, strideD, offsetD + (i * strideD),
			e, strideE, offsetE + (i * strideE),
			TAU, strideTAU, offsetTAU + (i * strideTAU)
		);
	}

	return 0;
}


// EXPORTS //

export default zhetrd;
