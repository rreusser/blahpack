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

import zhetf2rook from './../../zhetf2_rook/lib/base.js';
import zlahefrook from './../../zlahef_rook/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KB_OUT = new Int32Array( 1 );


// MAIN //

/**
* Computes the factorization of a complex Hermitian matrix `A` using the bounded Bunch-Kaufman ("rook") diagonal pivoting method (blocked algorithm).
*
* ```text
* A = U*D*(U^H)  or  A = L*D*(L^H)
* ```
*
* where `U` (or `L`) is a product of permutation and unit upper (lower) triangular matrices, and `D` is Hermitian and block diagonal with `1x1` and `2x2` diagonal blocks.
*
* ## Notes
*
* -   This is the HERMITIAN factorization (not symmetric). Diagonal entries of `D` are real and the conjugate transpose `A^H` is used.
* -   Pivot indices follow the stdlib bitwise-NOT convention: `1x1` pivots use non-negative 0-based indices; for a `2x2` pivot block, BOTH entries are negative and each encodes its own swap target via bitwise NOT (i.e., `~IPIV[k]` gives the 0-based index of the row/column swapped with `k`).
* -   Because rook pivoting performs an extra row/column search at each step, the two entries of a `2x2` block can encode different swap targets (unlike standard Bunch-Kaufman, where both entries of a block reference the same off-diagonal index).
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {Complex128Array} A - input/output Hermitian matrix (column-major)
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - complex-element offset for `A`
* @param {Int32Array} IPIV - pivot index output array, length `N` (0-based)
* @param {integer} strideIPIV - stride for `IPIV`
* @param {NonNegativeInteger} offsetIPIV - index offset for `IPIV`
* @param {Complex128Array} WORK - workspace; base.js never allocates. Length from `offsetWork` must be at least `1`; a length of at least `N*NB` (`NB = 64`, from `ilaenv`) enables the full blocked algorithm, and a shorter one shrinks the block size to `floor(length/N)` or, below `2`, uses the unblocked algorithm.
* @param {integer} strideWork - stride for `WORK`
* @param {NonNegativeInteger} offsetWork - index offset for `WORK`
* @returns {integer} `info` - `0` if successful; `k>0` (1-based) if `D(k,k)` is exactly zero
*/
function zhetrfRook( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork ) {
	const kbOut = KB_OUT;
	kbOut[ 0 ] = 0;
	let ldwork, nbmin, lwork, result, iinfo, ipidx, info, nb, kb, k, j;

	info = 0;

	if ( N === 0 ) {
		return 0;
	}

	// As in the reference, shrink the block size to fit the caller's WORK (an LDWORK-by-NB matrix W used by the panel kernel); below NBMIN, use unblocked code throughout:
	nb = ilaenv( 1, 'ZHETRF_ROOK', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );
	nbmin = 2;
	ldwork = N;
	if ( nb > 1 && nb < N ) {
		lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
		if ( lwork < ldwork * nb ) {
			nb = Math.max( Math.floor( lwork / ldwork ), 1 );
			nbmin = Math.max( 2, ilaenv( 2, 'ZHETRF_ROOK', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) );
		}
	}
	if ( nb < nbmin ) {
		nb = N; // Use the unblocked code path for everything
	}

	if ( uplo === 'upper' ) {
		// Factorize A as U*D*U^H using the upper triangle of A.
		// K is the main loop index (1-based for clarity, matching Fortran), decreasing from N to 1 in steps of KB.
		k = N;
		while ( k >= 1 ) {
			if ( k > nb ) {
				// Use blocked code to factor columns k-kb+1:k of A:
				result = zlahefrook( 'upper', k, nb, kbOut, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, ldwork * strideWork, offsetWork );
				kb = kbOut[ 0 ];
				iinfo = result;
			} else {
				// Use the unblocked kernel for the remaining leading submatrix:
				iinfo = zhetf2rook( 'upper', k, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV );
				kb = k;
			}

			// Set INFO on first failure encountered.
			if ( info === 0 && iinfo > 0 ) {
				info = iinfo;
			}

			// Note: zhetrf_rook (unlike zhetrf_rk) does NOT apply post-factorization permutations to the trailing submatrix — zlahef_rook performs all required swaps internally during the panel factorization.

			k -= kb;
		}
	} else {
		// Factorize A as L*D*L^H using the lower triangle of A.
		// K is the main loop index (1-based for clarity, matching Fortran), starting at 1 and increasing by KB.
		k = 1;
		while ( k <= N ) {
			if ( k <= N - nb ) {
				// Use blocked code on submatrix starting at (k,k):
				result = zlahefrook( 'lower', N - k + 1, nb, kbOut, A, strideA1, strideA2, offsetA + ( ( k - 1 ) * strideA1 ) + ( ( k - 1 ) * strideA2 ), IPIV, strideIPIV, offsetIPIV + ( ( k - 1 ) * strideIPIV ), WORK, strideWork, ldwork * strideWork, offsetWork );
				kb = kbOut[ 0 ];
				iinfo = result;
			} else {
				// Use the unblocked kernel for the trailing submatrix:
				iinfo = zhetf2rook( 'lower', N - k + 1, A, strideA1, strideA2, offsetA + ( ( k - 1 ) * strideA1 ) + ( ( k - 1 ) * strideA2 ), IPIV, strideIPIV, offsetIPIV + ( ( k - 1 ) * strideIPIV ) );
				kb = N - k + 1;
			}

			// Set INFO on first failure encountered (offset by k-1 since panel is local).
			if ( info === 0 && iinfo > 0 ) {
				info = iinfo + k - 1;
			}

			// Adjust pivot indices in the just-factored panel to refer to the global matrix.
			// Panel-local IPIV is 0-based relative to the submatrix. We need to add (k-1) to each.
			// Positive entries (1x1 pivots) become panel_local + (k-1).
			// Negative entries (2x2 pivots) follow the bitwise-NOT convention: ~p_local → ~(p_local + k - 1).
			for ( j = k; j <= k + kb - 1; j += 1 ) {
				ipidx = offsetIPIV + ( ( j - 1 ) * strideIPIV );
				if ( IPIV[ ipidx ] >= 0 ) {
					IPIV[ ipidx ] += k - 1;
				} else {
					IPIV[ ipidx ] = ~( ( ~IPIV[ ipidx ] ) + ( k - 1 ) );
				}
			}

			k += kb;
		}
	}

	return info;
}


// EXPORTS //

export default zhetrfRook;
