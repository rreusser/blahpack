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

import zhetf2 from '../../zhetf2/lib/base.js';
import zlahef from '../../zlahef/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const KB_OUT = new Int32Array( 1 );


// MAIN //

/**
* Computes the factorization of a complex Hermitian matrix using Bunch-Kaufman
* diagonal pivoting: A = U·D·Uᴴ or A = L·D·Lᴴ.
*
* Uses blocked algorithm (zlahef) for large matrices and unblocked (zhetf2)
* for small trailing/leading submatrices.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'` indicating upper or lower triangular storage
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - input/output matrix
* @param {integer} strideA1 - first stride of A
* @param {integer} strideA2 - second stride of A
* @param {NonNegativeInteger} offsetA - offset into A
* @param {Int32Array} IPIV - output pivot indices (0-based)
* @param {integer} strideIPIV - stride of IPIV
* @param {NonNegativeInteger} offsetIPIV - offset into IPIV
* @param {Complex128Array} WORK - workspace (length >= 1; N*NB, with `NB = 64` from `ilaenv`, enables the full blocked algorithm); if `null`, a workspace of optimal size is allocated
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @returns {integer} info value
*/
function zhetrf( uplo, N, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, offsetWork ) {
	const kbOut = KB_OUT;
	let ldwork, nbmin, result, iinfo, lwork, info, nb, kb, k, j;

	info = 0;
	if ( N === 0 ) {
		return 0;
	}

	// As in the reference, shrink the block size to fit the caller's WORK (an LDWORK-by-NB matrix W used by zlahef); below NBMIN, use unblocked code throughout:
	nb = ilaenv( 1, 'ZHETRF', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 );
	nbmin = 2;
	ldwork = N;
	if ( nb > 1 && nb < N ) {
		lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
		if ( lwork < ldwork * nb ) {
			nb = Math.max( Math.floor( lwork / ldwork ), 1 );
			nbmin = Math.max( 2, ilaenv( 2, 'ZHETRF', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) );
		}
	}
	if ( nb < nbmin || nb >= N ) {
		nb = N; // Use unblocked code for everything
	}

	if ( uplo === 'upper' ) {
		k = N;
		while ( k >= 1 ) {
			if ( k > nb ) {
				result = zlahef( 'upper', k, nb, kbOut, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV, WORK, strideWork, ldwork * strideWork, offsetWork );
				kb = kbOut[ 0 ];
				iinfo = result;
			} else {
				iinfo = zhetf2( 'upper', k, A, strideA1, strideA2, offsetA, IPIV, strideIPIV, offsetIPIV );
				kb = k;
			}
			if ( info === 0 && iinfo > 0 ) {
				info = iinfo;
			}
			k -= kb;
		}
	} else {
		k = 0;
		while ( k < N ) {
			if ( k <= N - nb - 1 ) {
				result = zlahef( 'lower', N - k, nb, kbOut, A, strideA1, strideA2, offsetA + (k * strideA1) + (k * strideA2), IPIV, strideIPIV, offsetIPIV + (k * strideIPIV), WORK, strideWork, ldwork * strideWork, offsetWork );
				kb = kbOut[ 0 ];
				iinfo = result;
			} else {
				iinfo = zhetf2( 'lower', N - k, A, strideA1, strideA2, offsetA + (k * strideA1) + (k * strideA2), IPIV, strideIPIV, offsetIPIV + (k * strideIPIV) );
				kb = N - k;
			}
			if ( info === 0 && iinfo > 0 ) {
				info = iinfo + k;
			}
			// Adjust IPIV for lower: offset indices by k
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

export default zhetrf;
