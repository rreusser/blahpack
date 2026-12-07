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

import mixed from '../../../mixed.js';
import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const THRESH = 0.1;
const SMALL = dlamch( 'safe-minimum' ) / dlamch( 'precision' );
const LARGE = 1.0 / SMALL;


// MAIN //

/**
* Equilibrates a complex general band matrix using row and column scaling factors.
*
* The band matrix AB has KL subdiagonals and KU superdiagonals. In band
* storage, element A(i,j) is stored at AB(KU+1+i-j, j) (1-based Fortran),
* i.e., at row offset (ku+i-j) and column j (0-based JS).
*
* Returns 'none' (no equilibration), 'row' (row only), 'column' (column only),
* or 'both' (both row and column).
*
* @private
* @param {NonNegativeInteger} M - number of rows of the matrix A
* @param {NonNegativeInteger} N - number of columns of the matrix A
* @param {NonNegativeInteger} kl - number of subdiagonals
* @param {NonNegativeInteger} ku - number of superdiagonals
* @param {Complex128Array} AB - band matrix in band storage
* @param {integer} strideAB1 - stride of the first dimension of `AB` (complex elements)
* @param {integer} strideAB2 - stride of the second dimension of `AB` (complex elements)
* @param {NonNegativeInteger} offsetAB - index offset for `AB` (complex elements)
* @param {Float64Array} r - row scale factors, length M
* @param {integer} strideR - stride for `r`
* @param {NonNegativeInteger} offsetR - index offset for `r`
* @param {Float64Array} c - column scale factors, length N
* @param {integer} strideC - stride for `c`
* @param {NonNegativeInteger} offsetC - index offset for `c`
* @param {number} rowcnd - ratio of smallest to largest R(i)
* @param {number} colcnd - ratio of smallest to largest C(i)
* @param {number} amax - absolute value of largest matrix entry
* @param {Array<string>} equed - specifies the form of equilibration that was done. `'none'`: No equilibration `'row'`: Row equilibration, i.e., A has been premultiplied by diag(R). `'column'`: Column equilibration, i.e., A has been postmultiplied by diag(C). `'both'`: Both row and column equilibration, i.e., A has been replaced by diag(R) * A * diag(C).
* @returns {Complex128Array} `AB`
*/
function zlaqgb( M, N, kl, ku, AB, strideAB1, strideAB2, offsetAB, r, strideR, offsetR, c, strideC, offsetC, rowcnd, colcnd, amax, equed ) {
	let imax, imin, cj, ri, sf, zr, zi, ia, i, j;

	// Quick return if possible
	if ( M <= 0 || N <= 0 ) {
		equed[ 0 ] = 'none';
		return AB;
	}

	// Get Float64 view and compute double-based strides
	const ABv = reinterpret( AB, 0 );
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const oAB = offsetAB * 2;

	if ( rowcnd >= THRESH && amax >= SMALL && amax <= LARGE ) {
		// No row scaling
		if ( colcnd >= THRESH ) {
			// No column scaling
			equed[ 0 ] = 'none';
			return AB;
		}
		// Column scaling only: AB(ku+1+i-j, j) *= C(j)
		for ( j = 0; j < N; j++ ) {
			cj = c[ offsetC + ( j * strideC ) ];
			imin = ( j - ku > 0 ) ? j - ku : 0;           // max(1, j+1-ku) in 0-based
			imax = ( M < j + kl + 1 ) ? M : j + kl + 1;   // min(m, j+1+kl) in 0-based
			for ( i = imin; i < imax; i++ ) {
				ia = oAB + ( ( ku + i - j ) * sa1 ) + ( j * sa2 );
				zr = ABv[ ia ];
				zi = ABv[ ia + 1 ];
				ABv[ ia ] = mixed.rmulRe( cj, zr, zi );
				ABv[ ia + 1 ] = mixed.rmulIm( cj, zr, zi );
			}
		}
		equed[ 0 ] = 'column';
		return AB;
	}
	if ( colcnd >= THRESH ) {
		// Row scaling only: AB(ku+1+i-j, j) *= R(i)
		for ( j = 0; j < N; j++ ) {
			imin = ( j - ku > 0 ) ? j - ku : 0;
			imax = ( M < j + kl + 1 ) ? M : j + kl + 1;
			for ( i = imin; i < imax; i++ ) {
				ri = r[ offsetR + ( i * strideR ) ];
				ia = oAB + ( ( ku + i - j ) * sa1 ) + ( j * sa2 );
				zr = ABv[ ia ];
				zi = ABv[ ia + 1 ];
				ABv[ ia ] = mixed.rmulRe( ri, zr, zi );
				ABv[ ia + 1 ] = mixed.rmulIm( ri, zr, zi );
			}
		}
		equed[ 0 ] = 'row';
		return AB;
	}
	// Both row and column scaling: AB(ku+1+i-j, j) *= C(j) * R(i)
	for ( j = 0; j < N; j++ ) {
		cj = c[ offsetC + ( j * strideC ) ];
		imin = ( j - ku > 0 ) ? j - ku : 0;
		imax = ( M < j + kl + 1 ) ? M : j + kl + 1;
		for ( i = imin; i < imax; i++ ) {
			ri = r[ offsetR + ( i * strideR ) ];
			ia = oAB + ( ( ku + i - j ) * sa1 ) + ( j * sa2 );
			sf = cj * ri;
			zr = ABv[ ia ];
			zi = ABv[ ia + 1 ];
			ABv[ ia ] = mixed.rmulRe( sf, zr, zi );
			ABv[ ia + 1 ] = mixed.rmulIm( sf, zr, zi );
		}
	}
	equed[ 0 ] = 'both';
	return AB;
}


// EXPORTS //

export default zlaqgb;
