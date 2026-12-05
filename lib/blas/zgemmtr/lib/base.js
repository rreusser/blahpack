/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function */

// MODULES //

import { reinterpret, real, imag } from '../../../util.js';


// MAIN //

/**
* Performs the matrix-matrix operation `C := α·op(A)·op(B) + β·C`, updating only the upper or lower triangular part of the N-by-N matrix `C`.
*
* ## Notes
*
* -   `op(X)` is one of `X`, `X^T`, or `X^H`. `op(A)` is N-by-K and `op(B)` is
*     K-by-N. The triangle of `C` that `uplo` does not select is not referenced.
* -   The loop structure follows the reference: when `op(A) = A` each column of
*     the selected triangle is scaled by `β` and then updated column-wise
*     (`C(:,j) += (α·op(B)(l,j))·A(:,l)`); otherwise each element is formed as a
*     dot product and combined as `α·temp + β·C(i,j)`. The `transb` choice is
*     folded into the strides used to read `op(B)(l,j)`, and conjugation into a
*     sign (±1) on the imaginary part, which is exact.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper (`'upper'`) or lower (`'lower'`) triangular part of `C` is updated
* @param {TransposeOperation} transa - specifies `op(A)`: `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {TransposeOperation} transb - specifies `op(B)`: `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {NonNegativeInteger} N - order of the matrix `C` (rows of `op(A)`, columns of `op(B)`)
* @param {NonNegativeInteger} K - columns of `op(A)` and rows of `op(B)`
* @param {Complex128} alpha - complex scalar multiplying `op(A)·op(B)`
* @param {Complex128Array} A - complex input matrix
* @param {integer} strideA1 - stride of the first dimension of `A` (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Complex128Array} B - complex input matrix
* @param {integer} strideB1 - stride of the first dimension of `B` (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of `B` (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for `B` (in complex elements)
* @param {Complex128} beta - complex scalar multiplying `C`
* @param {Complex128Array} C - complex input/output matrix; only the `uplo` triangle is referenced and overwritten
* @param {integer} strideC1 - stride of the first dimension of `C` (in complex elements)
* @param {integer} strideC2 - stride of the second dimension of `C` (in complex elements)
* @param {NonNegativeInteger} offsetC - starting index for `C` (in complex elements)
* @returns {Complex128Array} `C`
*/
function zgemmtr( uplo, transa, transb, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let istart, istop, tempR, tempI, aR, aI, bR, bI, cR, cI, ia, ib, ic, i, j, l;

	if ( N === 0 ) {
		return C;
	}
	const upper = ( uplo === 'upper' );
	const nota = ( transa === 'no-transpose' );
	const notb = ( transb === 'no-transpose' );

	// Conjugation is a sign on the imaginary part (exact):
	const csa = ( transa === 'conjugate-transpose' ) ? -1.0 : 1.0;
	const csb = ( transb === 'conjugate-transpose' ) ? -1.0 : 1.0;

	const alphaR = real( alpha );
	const alphaI = imag( alpha );
	const betaR = real( beta );
	const betaI = imag( beta );
	const betaZero = ( betaR === 0.0 && betaI === 0.0 );
	const betaOne = ( betaR === 1.0 && betaI === 0.0 );

	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const Cv = reinterpret( C, 0 );
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const oC = offsetC * 2;
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sc1 = strideC1 * 2;
	const sc2 = strideC2 * 2;

	// Strides of op(B)(l,j) along l and along j: B(L,J) when notb, else B(J,L):
	const sbl = ( notb ) ? strideB1 * 2 : strideB2 * 2;
	const sbj = ( notb ) ? strideB2 * 2 : strideB1 * 2;

	// When alpha is zero, scale the selected triangle by beta and return:
	if ( alphaR === 0.0 && alphaI === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			istart = ( upper ) ? 0 : j;
			istop = ( upper ) ? j : N - 1;
			ic = oC + ( istart * sc1 ) + ( j * sc2 );
			for ( i = istart; i <= istop; i++ ) {
				if ( betaZero ) {
					Cv[ ic ] = 0.0;
					Cv[ ic + 1 ] = 0.0;
				} else {
					// C(i,j) = beta * C(i,j)
					cR = Cv[ ic ];
					cI = Cv[ ic + 1 ];
					Cv[ ic ] = ( betaR * cR ) - ( betaI * cI );
					Cv[ ic + 1 ] = ( betaR * cI ) + ( betaI * cR );
				}
				ic += sc1;
			}
		}
		return C;
	}

	if ( nota ) {
		// C := alpha*A*op(B) + beta*C, column by column:
		for ( j = 0; j < N; j++ ) {
			istart = ( upper ) ? 0 : j;
			istop = ( upper ) ? j : N - 1;
			if ( betaZero ) {
				ic = oC + ( istart * sc1 ) + ( j * sc2 );
				for ( i = istart; i <= istop; i++ ) {
					Cv[ ic ] = 0.0;
					Cv[ ic + 1 ] = 0.0;
					ic += sc1;
				}
			} else if ( !betaOne ) {
				ic = oC + ( istart * sc1 ) + ( j * sc2 );
				for ( i = istart; i <= istop; i++ ) {
					// C(i,j) = beta * C(i,j)
					cR = Cv[ ic ];
					cI = Cv[ ic + 1 ];
					Cv[ ic ] = ( betaR * cR ) - ( betaI * cI );
					Cv[ ic + 1 ] = ( betaR * cI ) + ( betaI * cR );
					ic += sc1;
				}
			}
			for ( l = 0; l < K; l++ ) {
				// temp = alpha * op(B)(l,j)
				ib = oB + ( l * sbl ) + ( j * sbj );
				bR = Bv[ ib ];
				bI = csb * Bv[ ib + 1 ];
				tempR = ( alphaR * bR ) - ( alphaI * bI );
				tempI = ( alphaR * bI ) + ( alphaI * bR );
				ia = oA + ( istart * sa1 ) + ( l * sa2 );
				ic = oC + ( istart * sc1 ) + ( j * sc2 );
				for ( i = istart; i <= istop; i++ ) {
					// C(i,j) = C(i,j) + temp * A(i,l)
					aR = Av[ ia ];
					aI = Av[ ia + 1 ];
					Cv[ ic ] += ( tempR * aR ) - ( tempI * aI );
					Cv[ ic + 1 ] += ( tempR * aI ) + ( tempI * aR );
					ia += sa1;
					ic += sc1;
				}
			}
		}
		return C;
	}

	// C := alpha*op(A)*op(B) + beta*C with op(A) = A^T or A^H, element by element:
	for ( j = 0; j < N; j++ ) {
		istart = ( upper ) ? 0 : j;
		istop = ( upper ) ? j : N - 1;
		ic = oC + ( istart * sc1 ) + ( j * sc2 );
		for ( i = istart; i <= istop; i++ ) {
			// temp = sum_l op(A)(i,l) * op(B)(l,j), with op(A)(i,l) = A(l,i) or conj(A(l,i))
			tempR = 0.0;
			tempI = 0.0;
			ia = oA + ( i * sa2 );
			ib = oB + ( j * sbj );
			for ( l = 0; l < K; l++ ) {
				aR = Av[ ia ];
				aI = csa * Av[ ia + 1 ];
				bR = Bv[ ib ];
				bI = csb * Bv[ ib + 1 ];
				tempR += ( aR * bR ) - ( aI * bI );
				tempI += ( aR * bI ) + ( aI * bR );
				ia += sa1;
				ib += sbl;
			}
			if ( betaZero ) {
				// C(i,j) = alpha * temp
				Cv[ ic ] = ( alphaR * tempR ) - ( alphaI * tempI );
				Cv[ ic + 1 ] = ( alphaR * tempI ) + ( alphaI * tempR );
			} else {
				// C(i,j) = alpha * temp + beta * C(i,j)
				cR = Cv[ ic ];
				cI = Cv[ ic + 1 ];
				Cv[ ic ] = ( ( alphaR * tempR ) - ( alphaI * tempI ) ) + ( ( betaR * cR ) - ( betaI * cI ) );
				Cv[ ic + 1 ] = ( ( alphaR * tempI ) + ( alphaI * tempR ) ) + ( ( betaR * cI ) + ( betaI * cR ) );
			}
			ic += sc1;
		}
	}
	return C;
}


// EXPORTS //

export default zgemmtr;
