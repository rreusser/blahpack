/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements */

// MODULES //

import { reinterpret, real, imag } from '../../../util.js';
import mixed from '../../../mixed.js';


// MAIN //

/**
* Performs the Hermitian banded matrix-vector operation `y := alpha*A*x + beta*y`.
*
* Alpha and beta are complex scalars, x and y are N-element complex vectors,
* and A is an N-by-N Hermitian band matrix with K super-diagonals, stored in
* band format.
*
* Upper band storage: the diagonal is at row K, and element `A(i,j)` of the
* full matrix is at band position `A_band[K+i-j, j]`.
*
* Lower band storage: the diagonal is at row 0, and element `A(i,j)` of the
* full matrix is at band position `A_band[i-j, j]`.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper or lower triangle is stored: `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} K - number of super-diagonals (or sub-diagonals)
* @param {Complex128} alpha - complex scalar constant
* @param {Complex128Array} A - band matrix in band storage
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Complex128Array} x - complex input vector
* @param {integer} strideX - stride length for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @param {Complex128} beta - complex scalar constant
* @param {Complex128Array} y - complex input/output vector
* @param {integer} strideY - stride length for `y` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `y` (in complex elements)
* @returns {Complex128Array} `y`
*/
function zhbmv( uplo, N, K, alpha, A, strideA1, strideA2, offsetA, x, strideX, offsetX, beta, y, strideY, offsetY ) {
	let temp1R, temp1I, temp2R, temp2I, kplus1, aijR, aijI, ajjR, ix, iy, jx;
	let jy, kx, ky, ia, tr, l, i, j;

	if ( N === 0 ) {
		return y;
	}

	const alphaR = real( alpha );
	const alphaI = imag( alpha );
	const betaR = real( beta );
	const betaI = imag( beta );

	// Quick return if alpha=0 and beta=1
	if ( alphaR === 0.0 && alphaI === 0.0 && betaR === 1.0 && betaI === 0.0 ) {
		return y;
	}

	const Av = reinterpret( A, 0 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );

	const oA = offsetA * 2;
	const oX = offsetX * 2;
	const oY = offsetY * 2;
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sx = strideX * 2;
	const sy = strideY * 2;

	kx = oX;
	ky = oY;

	// First form y := beta * y
	if ( betaR !== 1.0 || betaI !== 0.0 ) {
		iy = ky;
		if ( betaR === 0.0 && betaI === 0.0 ) {
			for ( i = 0; i < N; i += 1 ) {
				yv[ iy ] = 0.0;
				yv[ iy + 1 ] = 0.0;
				iy += sy;
			}
		} else {
			for ( i = 0; i < N; i += 1 ) {
				// y[i] = beta * y[i]
				tr = ( betaR * yv[ iy ] ) - ( betaI * yv[ iy + 1 ] );
				yv[ iy + 1 ] = ( betaR * yv[ iy + 1 ] ) + ( betaI * yv[ iy ] );
				yv[ iy ] = tr;
				iy += sy;
			}
		}
	}

	if ( alphaR === 0.0 && alphaI === 0.0 ) {
		return y;
	}

	if ( uplo === 'upper' ) {
		// Form y when upper triangle of A is stored.
		// Band storage: diagonal at row K, element A(i,j) at row K+i-j.
		kplus1 = K;
		jx = kx;
		jy = ky;
		for ( j = 0; j < N; j += 1 ) {
			// temp1 = alpha * x[jx]
			temp1R = ( alphaR * xv[ jx ] ) - ( alphaI * xv[ jx + 1 ] );
			temp1I = ( alphaR * xv[ jx + 1 ] ) + ( alphaI * xv[ jx ] );
			temp2R = 0.0;
			temp2I = 0.0;
			l = kplus1 - j;
			ix = kx;
			iy = ky;
			for ( i = Math.max( 0, j - K ); i < j; i += 1 ) {
				// Band row = l + i = K + i - j (0-based)
				ia = oA + ( ( l + i ) * sa1 ) + ( j * sa2 );
				aijR = Av[ ia ];
				aijI = Av[ ia + 1 ];

				// y[iy] += temp1 * A[i,j]
				yv[ iy ] += ( temp1R * aijR ) - ( temp1I * aijI );
				yv[ iy + 1 ] += ( temp1R * aijI ) + ( temp1I * aijR );

				// temp2 += conj(A[i,j]) * x[ix]
				temp2R += ( aijR * xv[ ix ] ) + ( aijI * xv[ ix + 1 ] );
				temp2I += ( aijR * xv[ ix + 1 ] ) - ( aijI * xv[ ix ] );
				ix += sx;
				iy += sy;
			}

			// Diagonal element: band row = K. A(j,j) is real for Hermitian matrix.
			ia = oA + ( kplus1 * sa1 ) + ( j * sa2 );
			ajjR = Av[ ia ]; // real part of A(j,j); imag is 0 for Hermitian

			// y[jy] += temp1 * real(A[j,j]) + alpha * temp2
			yv[ jy ] = ( yv[ jy ] + mixed.rmulRe( ajjR, temp1R, temp1I ) ) + ( ( alphaR * temp2R ) - ( alphaI * temp2I ) ); // Fortran: (y + a) + b
			yv[ jy + 1 ] = ( yv[ jy + 1 ] + mixed.rmulIm( ajjR, temp1R, temp1I ) ) + ( ( alphaR * temp2I ) + ( alphaI * temp2R ) ); // Fortran: (y + a) + b
			jx += sx;
			jy += sy;
			if ( j >= K ) {
				kx += sx;
				ky += sy;
			}
		}
	} else {
		// Form y when lower triangle of A is stored.
		// Band storage: diagonal at row 0, element A(i,j) at row i-j.
		jx = kx;
		jy = ky;
		for ( j = 0; j < N; j += 1 ) {
			// temp1 = alpha * x[jx]
			temp1R = ( alphaR * xv[ jx ] ) - ( alphaI * xv[ jx + 1 ] );
			temp1I = ( alphaR * xv[ jx + 1 ] ) + ( alphaI * xv[ jx ] );
			temp2R = 0.0;
			temp2I = 0.0;

			// Diagonal element: band row = 0. A(j,j) is real for Hermitian matrix.
			ia = oA + ( j * sa2 );
			ajjR = Av[ ia ];
			yv[ jy ] += mixed.rmulRe( ajjR, temp1R, temp1I );
			yv[ jy + 1 ] += mixed.rmulIm( ajjR, temp1R, temp1I );
			l = -j;
			ix = jx;
			iy = jy;
			for ( i = j + 1; i < Math.min( N, j + K + 1 ); i += 1 ) {
				ix += sx;
				iy += sy;

				// Band row = l + i = i - j
				ia = oA + ( ( l + i ) * sa1 ) + ( j * sa2 );
				aijR = Av[ ia ];
				aijI = Av[ ia + 1 ];

				// y[iy] += temp1 * A[i,j]
				yv[ iy ] += ( temp1R * aijR ) - ( temp1I * aijI );
				yv[ iy + 1 ] += ( temp1R * aijI ) + ( temp1I * aijR );

				// temp2 += conj(A[i,j]) * x[ix]
				temp2R += ( aijR * xv[ ix ] ) + ( aijI * xv[ ix + 1 ] );
				temp2I += ( aijR * xv[ ix + 1 ] ) - ( aijI * xv[ ix ] );
			}
			// y[jy] += alpha * temp2
			yv[ jy ] += ( alphaR * temp2R ) - ( alphaI * temp2I );
			yv[ jy + 1 ] += ( alphaR * temp2I ) + ( alphaI * temp2R );
			jx += sx;
			jy += sy;
		}
	}
	return y;
}


// EXPORTS //

export default zhbmv;
