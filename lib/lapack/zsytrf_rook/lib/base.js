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

import zsytf2Rook from '../../zsytf2_rook/lib/base.js';
import zlasyfRook from '../../zlasyf_rook/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KB_OUT = new Int32Array( 1 );


// MAIN //

/**
* Computes the factorization of a complex symmetric matrix `A` using the bounded Bunch-Kaufman ("rook") diagonal pivoting method (blocked algorithm).
*
* `A = U*D*U^T  or  A = L*D*L^T`
*
* where `U` (or `L`) is a product of permutation and unit upper (lower) triangular matrices, and `D` is symmetric (NOT Hermitian) and block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
*
* ## Notes
*
* -   `A` is treated as a **complex symmetric** matrix (`A = A^T`). No conjugation is applied to mirrored entries; diagonal entries may be fully complex.
* -   Pivot indices follow the stdlib bitwise-NOT convention: 1x1 pivots use non-negative 0-based indices; for a 2x2 pivot block, BOTH entries are negative and each encodes its own swap target via bitwise NOT (i.e., `~IPIV[k]` gives the 0-based index of the row/column swapped with `k`).
* -   Because rook pivoting performs an extra row/column search at each step, the two entries of a 2x2 block can encode different swap targets (unlike standard Bunch-Kaufman, where both entries of a block reference the same off-diagonal index).
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {Complex128Array} A - input/output complex symmetric matrix (column-major)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for `A` (in complex elements)
* @param {Int32Array} IPIV - pivot index output array, length `N` (0-based)
* @param {integer} strideIPIV - stride for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - index offset for `IPIV`
* @param {Complex128Array} WORK - workspace; base.js never allocates. Length from `offsetWork` must be at least `1`; a length of at least `N*NB` (`NB = 64`, from `ilaenv`) enables the full blocked algorithm, and a shorter one shrinks the block size to `floor(length/N)` or, below `NBMIN` (8, from `ilaenv`), uses the unblocked algorithm.
* @param {integer} strideWork - stride for `WORK` (in complex elements)
* @param {NonNegativeInteger} offsetWork - index offset for `WORK` (in complex elements)
* @returns {integer} `info` - 0 if successful, k>0 (1-based) if `D(k,k)` is exactly zero
*/
function zsytrfRook( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork ) {
	const kbOut = KB_OUT;
	kbOut[ 0 ] = 0;
	let ldwork, nbmin, lwork, result, iinfo, info, nb, kb, k, j;

	const sa1 = strideA1;
	const sa2 = strideA2;
	info = 0;

	if ( N === 0 ) {
		return 0;
	}

	// As in the reference, shrink the block size to fit the caller's WORK (an LDWORK-by-NB matrix W used by the panel kernel); below NBMIN, use unblocked code throughout:
	nb = ilaenv( 1, 'ZSYTRF_ROOK', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );
	nbmin = 2;
	ldwork = N;
	if ( nb > 1 && nb < N ) {
		lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
		if ( lwork < ldwork * nb ) {
			nb = Math.max( Math.floor( lwork / ldwork ), 1 );
			nbmin = Math.max( 2, ilaenv( 2, 'ZSYTRF_ROOK', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) );
		}
	}
	if ( nb < nbmin ) {
		nb = N; // Use the unblocked code path for everything
	}

	if ( uplo === 'upper' ) {
		// Factorize A as U*D*U^T using the upper triangle. K is the number of remaining rows/columns; processes from right to left.
		k = N;
		while ( k >= 1 ) {
			if ( k > nb ) {
				// Use blocked code for this panel:
				result = zlasyfRook( 'upper', k, nb, kbOut, A, sa1, sa2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, ldwork * strideWork, offsetWork );
				kb = kbOut[ 0 ];
				iinfo = result;
			} else {
				// Use unblocked code for the remaining columns:
				iinfo = zsytf2Rook( 'upper', k, A, sa1, sa2, offsetA, IPIV, strideIPIV, offsetIPIV );
				kb = k;
			}

			// Set info if a zero pivot was encountered:
			if ( info === 0 && iinfo > 0 ) {
				info = iinfo;
			}

			k -= kb;
		}
	} else {
		// Factorize A as L*D*L^T using the lower triangle. K is the leading column index; processes from left to right.
		k = 0;
		while ( k < N ) {
			if ( k <= N - nb - 1 ) {
				// Use blocked code:
				result = zlasyfRook( 'lower', N - k, nb, kbOut, A, sa1, sa2, offsetA + (k * sa1) + (k * sa2), IPIV, strideIPIV, offsetIPIV + (k * strideIPIV), WORK, strideWork, ldwork * strideWork, offsetWork );
				kb = kbOut[ 0 ];
				iinfo = result;
			} else {
				// Use unblocked code:
				iinfo = zsytf2Rook( 'lower', N - k, A, sa1, sa2, offsetA + (k * sa1) + (k * sa2), IPIV, strideIPIV, offsetIPIV + (k * strideIPIV) );
				kb = N - k;
			}

			// Set info:
			if ( info === 0 && iinfo > 0 ) {
				info = iinfo + k;
			}

			// Adjust IPIV for the lower case: indices stored by the panel kernel are 0-based relative to the submatrix and need an offset of `k` to become absolute. For 2x2 pivots (negative encodings), we re-wrap so that `~IPIV[j]` shifts by `k` while preserving the negative-encoding convention.
			for ( j = k; j < k + kb; j++ ) {
				if ( IPIV[ offsetIPIV + (j * strideIPIV) ] >= 0 ) {
					IPIV[ offsetIPIV + (j * strideIPIV) ] += k;
				} else {
					IPIV[ offsetIPIV + (j * strideIPIV) ] = ~( ( ~IPIV[ offsetIPIV + (j * strideIPIV) ] ) + k );
				}
			}

			k += kb;
		}
	}

	return info;
}


// EXPORTS //

export default zsytrfRook;
