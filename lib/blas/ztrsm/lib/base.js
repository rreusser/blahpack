/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-len, max-lines, max-lines-per-function, max-params, max-statements, no-continue */

// MODULES //

import { imag, minnum, real, reinterpret } from '../../../util.js';
import cmplx from '../../../cmplx.js';


// VARIABLES //

const CDIV = new Float64Array( 2 );

// Scratch for the reference order's complex divisions:
const RSCRATCH = new Float64Array( 6 );
const CONE = new Float64Array( [ 1.0, 0.0 ] ); // complex one, the numerator of reciprocals

// Saved input of the first column block solved (ticket 0156); grows on demand:
let SAVE = new Float64Array( 64 );


// FUNCTIONS //

/**
* Solves op(A)·X = α·B or X·op(A) = α·B in the reference's order, with its skips (`IF (B(K,J).NE.ZERO)`,
* `IF (A(K,J).NE.ZERO)`, `IF (ALPHA.NE.ONE)`).
*
* @private
* @param {string} side - `'left'` or `'right'`
* @param {string} uplo - `'upper'` or `'lower'`
* @param {string} transa - `'no-transpose'`, `'transpose'` or `'conjugate-transpose'`
* @param {string} diag - `'unit'` or `'non-unit'`
* @param {PositiveInteger} M - number of rows of B
* @param {PositiveInteger} N - number of columns of B
* @param {Complex128} alpha - nonzero scalar
* @param {Complex128Array} A - triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (complex elements)
* @param {Complex128Array} B - input/output matrix
* @param {integer} strideB1 - stride of the first dimension of B (complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (complex elements)
*/
function referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ) {
	const alphaR = real( alpha );
	const alphaI = imag( alpha );
	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const sb1 = strideB1 * 2;
	const sb2 = strideB2 * 2;
	const oA = offsetA * 2;
	const oB = offsetB * 2;
	const noconj = ( transa === 'transpose' );
	const nounit = ( diag === 'non-unit' );
	const upper = ( uplo === 'upper' );
	let tempR;
	let tempI;
	let ar;
	let ai;
	let br;
	let bi;
	let ia;
	let ib;
	let kb;
	let i;
	let j;
	let k;

	if ( side === 'left' ) {
		if ( transa === 'no-transpose' ) {
			// Form B := alpha*inv(A)*B
			if ( upper ) {
				// Left, Upper, No-transpose
				for ( j = 0; j < N; j++ ) {
					// Scale column j of B by alpha if alpha != (1,0)
					if ( alphaR !== 1.0 || alphaI !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							ib = oB + (i * sb1) + (j * sb2);
							br = Bv[ ib ];
							bi = Bv[ ib + 1 ];

							// B[i,j] = alpha * B[i,j]
							Bv[ ib ] = (alphaR * br) - (alphaI * bi);
							Bv[ ib + 1 ] = (alphaR * bi) + (alphaI * br);
						}
					}
					for ( k = M - 1; k >= 0; k-- ) {
						kb = oB + (k * sb1) + (j * sb2);
						br = Bv[ kb ];
						bi = Bv[ kb + 1 ];
						if ( br !== 0.0 || bi !== 0.0 ) {
							if ( nounit ) {
								// B[k,j] = B[k,j] / A[k,k]
								ia = oA + (k * sa1) + (k * sa2);
								cmplx.divAt( Bv, kb, Bv, kb, Av, ia );
								br = Bv[ kb ];
								bi = Bv[ kb + 1 ];
							}
							for ( i = 0; i < k; i++ ) {
								ib = oB + (i * sb1) + (j * sb2);
								ia = oA + (i * sa1) + (k * sa2);
								ar = Av[ ia ];
								ai = Av[ ia + 1 ];

								// B[i,j] -= B[k,j] * A[i,k]
								Bv[ ib ] -= (br * ar) - (bi * ai);
								Bv[ ib + 1 ] -= (br * ai) + (bi * ar);
							}
						}
					}
				}
			} else {
				// Left, Lower, No-transpose
				for ( j = 0; j < N; j++ ) {
					// Scale column j of B by alpha if alpha != (1,0)
					if ( alphaR !== 1.0 || alphaI !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							ib = oB + (i * sb1) + (j * sb2);
							br = Bv[ ib ];
							bi = Bv[ ib + 1 ];

							// B[i,j] = alpha * B[i,j]
							Bv[ ib ] = (alphaR * br) - (alphaI * bi);
							Bv[ ib + 1 ] = (alphaR * bi) + (alphaI * br);
						}
					}
					for ( k = 0; k < M; k++ ) {
						kb = oB + (k * sb1) + (j * sb2);
						br = Bv[ kb ];
						bi = Bv[ kb + 1 ];
						if ( br !== 0.0 || bi !== 0.0 ) {
							if ( nounit ) {
								// B[k,j] = B[k,j] / A[k,k]
								ia = oA + (k * sa1) + (k * sa2);
								cmplx.divAt( Bv, kb, Bv, kb, Av, ia );
								br = Bv[ kb ];
								bi = Bv[ kb + 1 ];
							}
							for ( i = k + 1; i < M; i++ ) {
								ib = oB + (i * sb1) + (j * sb2);
								ia = oA + (i * sa1) + (k * sa2);
								ar = Av[ ia ];
								ai = Av[ ia + 1 ];

								// B[i,j] -= B[k,j] * A[i,k]
								Bv[ ib ] -= (br * ar) - (bi * ai);
								Bv[ ib + 1 ] -= (br * ai) + (bi * ar);
							}
						}
					}
				}
			}
		} else if ( upper ) {
			// Form B := alpha*inv(A**T)*B or B := alpha*inv(A**H)*B; Left, Upper, Transpose/Conj-transpose
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (j * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];

					// Temp = alpha * B[i,j]
					tempR = (alphaR * br) - (alphaI * bi);
					tempI = (alphaR * bi) + (alphaI * br);
					if ( noconj ) {
						// Transpose (no conjugate)
						for ( k = 0; k < i; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = Av[ ia + 1 ];
							br = Bv[ kb ];
							bi = Bv[ kb + 1 ];

							// Temp -= A[k,i] * B[k,j]
							tempR -= (ar * br) - (ai * bi);
							tempI -= (ar * bi) + (ai * br);
						}
						if ( nounit ) {
							// Temp = temp / A[i,i]
							ia = oA + (i * sa1) + (i * sa2);
							Bv[ ib ] = tempR;
							Bv[ ib + 1 ] = tempI;
							cmplx.divAt( Bv, ib, Bv, ib, Av, ia );
							continue;
						}
					} else {
						// Conjugate transpose
						for ( k = 0; k < i; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = -Av[ ia + 1 ]; // conjugate
							br = Bv[ kb ];
							bi = Bv[ kb + 1 ];

							// Temp -= conj(A[k,i]) * B[k,j]
							tempR -= (ar * br) - (ai * bi);
							tempI -= (ar * bi) + (ai * br);
						}
						if ( nounit ) {
							// Temp = temp / conj(A[i,i])
							ia = oA + (i * sa1) + (i * sa2);
							Bv[ ib ] = tempR;
							Bv[ ib + 1 ] = tempI;

							// Place conjugated diagonal into RSCRATCH for divAt
							RSCRATCH[ 0 ] = Av[ ia ];
							RSCRATCH[ 1 ] = -Av[ ia + 1 ];
							cmplx.divAt( Bv, ib, Bv, ib, RSCRATCH, 0 );
							continue;
						}
					}
					Bv[ ib ] = tempR;
					Bv[ ib + 1 ] = tempI;
				}
			}
		} else {
			// Left, Lower, Transpose/Conj-transpose
			for ( j = 0; j < N; j++ ) {
				for ( i = M - 1; i >= 0; i-- ) {
					ib = oB + (i * sb1) + (j * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];

					// Temp = alpha * B[i,j]
					tempR = (alphaR * br) - (alphaI * bi);
					tempI = (alphaR * bi) + (alphaI * br);
					if ( noconj ) {
						// Transpose (no conjugate)
						for ( k = i + 1; k < M; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = Av[ ia + 1 ];
							br = Bv[ kb ];
							bi = Bv[ kb + 1 ];

							// Temp -= A[k,i] * B[k,j]
							tempR -= (ar * br) - (ai * bi);
							tempI -= (ar * bi) + (ai * br);
						}
						if ( nounit ) {
							// Temp = temp / A[i,i]
							ia = oA + (i * sa1) + (i * sa2);
							Bv[ ib ] = tempR;
							Bv[ ib + 1 ] = tempI;
							cmplx.divAt( Bv, ib, Bv, ib, Av, ia );
							continue;
						}
					} else {
						// Conjugate transpose
						for ( k = i + 1; k < M; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = -Av[ ia + 1 ]; // conjugate
							br = Bv[ kb ];
							bi = Bv[ kb + 1 ];

							// Temp -= conj(A[k,i]) * B[k,j]
							tempR -= (ar * br) - (ai * bi);
							tempI -= (ar * bi) + (ai * br);
						}
						if ( nounit ) {
							// Temp = temp / conj(A[i,i])
							ia = oA + (i * sa1) + (i * sa2);
							Bv[ ib ] = tempR;
							Bv[ ib + 1 ] = tempI;
							RSCRATCH[ 0 ] = Av[ ia ];
							RSCRATCH[ 1 ] = -Av[ ia + 1 ];
							cmplx.divAt( Bv, ib, Bv, ib, RSCRATCH, 0 );
							continue;
						}
					}
					Bv[ ib ] = tempR;
					Bv[ ib + 1 ] = tempI;
				}
			}
		}
	} else if ( transa === 'no-transpose' ) {
		// Form B := alpha*B*inv(A)
		if ( upper ) {
			// Right, Upper, No-transpose
			for ( j = 0; j < N; j++ ) {
				// Scale column j of B by alpha if alpha != (1,0)
				if ( alphaR !== 1.0 || alphaI !== 0.0 ) {
					for ( i = 0; i < M; i++ ) {
						ib = oB + (i * sb1) + (j * sb2);
						br = Bv[ ib ];
						bi = Bv[ ib + 1 ];

						// B[i,j] = alpha * B[i,j]
						Bv[ ib ] = (alphaR * br) - (alphaI * bi);
						Bv[ ib + 1 ] = (alphaR * bi) + (alphaI * br);
					}
				}
				for ( k = 0; k < j; k++ ) {
					ia = oA + (k * sa1) + (j * sa2);
					ar = Av[ ia ];
					ai = Av[ ia + 1 ];
					if ( ar !== 0.0 || ai !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							ib = oB + (i * sb1) + (j * sb2);
							kb = oB + (i * sb1) + (k * sb2);
							br = Bv[ kb ];
							bi = Bv[ kb + 1 ];

							// B[i,j] -= A[k,j] * B[i,k]
							Bv[ ib ] -= (ar * br) - (ai * bi);
							Bv[ ib + 1 ] -= (ar * bi) + (ai * br);
						}
					}
				}
				if ( nounit ) {
					// Temp = (1,0) / A[j,j], then B[i,j] = temp * B[i,j]
					ia = oA + (j * sa1) + (j * sa2);
					cmplx.divAt( RSCRATCH, 2, CONE, 0, Av, ia );
					tempR = RSCRATCH[ 2 ];
					tempI = RSCRATCH[ 3 ];
					for ( i = 0; i < M; i++ ) {
						ib = oB + (i * sb1) + (j * sb2);
						br = Bv[ ib ];
						bi = Bv[ ib + 1 ];

						// B[i,j] = temp * B[i,j]
						Bv[ ib ] = (tempR * br) - (tempI * bi);
						Bv[ ib + 1 ] = (tempR * bi) + (tempI * br);
					}
				}
			}
		} else {
			// Right, Lower, No-transpose
			for ( j = N - 1; j >= 0; j-- ) {
				// Scale column j of B by alpha if alpha != (1,0)
				if ( alphaR !== 1.0 || alphaI !== 0.0 ) {
					for ( i = 0; i < M; i++ ) {
						ib = oB + (i * sb1) + (j * sb2);
						br = Bv[ ib ];
						bi = Bv[ ib + 1 ];

						// B[i,j] = alpha * B[i,j]
						Bv[ ib ] = (alphaR * br) - (alphaI * bi);
						Bv[ ib + 1 ] = (alphaR * bi) + (alphaI * br);
					}
				}
				for ( k = j + 1; k < N; k++ ) {
					ia = oA + (k * sa1) + (j * sa2);
					ar = Av[ ia ];
					ai = Av[ ia + 1 ];
					if ( ar !== 0.0 || ai !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							ib = oB + (i * sb1) + (j * sb2);
							kb = oB + (i * sb1) + (k * sb2);
							br = Bv[ kb ];
							bi = Bv[ kb + 1 ];

							// B[i,j] -= A[k,j] * B[i,k]
							Bv[ ib ] -= (ar * br) - (ai * bi);
							Bv[ ib + 1 ] -= (ar * bi) + (ai * br);
						}
					}
				}
				if ( nounit ) {
					// Temp = (1,0) / A[j,j], then B[i,j] = temp * B[i,j]
					ia = oA + (j * sa1) + (j * sa2);
					cmplx.divAt( RSCRATCH, 2, CONE, 0, Av, ia );
					tempR = RSCRATCH[ 2 ];
					tempI = RSCRATCH[ 3 ];
					for ( i = 0; i < M; i++ ) {
						ib = oB + (i * sb1) + (j * sb2);
						br = Bv[ ib ];
						bi = Bv[ ib + 1 ];

						// B[i,j] = temp * B[i,j]
						Bv[ ib ] = (tempR * br) - (tempI * bi);
						Bv[ ib + 1 ] = (tempR * bi) + (tempI * br);
					}
				}
			}
		}
	} else if ( upper ) {
		// Form B := alpha*B*inv(A**T) or B := alpha*B*inv(A**H); Right, Upper, Transpose/Conj-transpose
		for ( k = N - 1; k >= 0; k-- ) {
			if ( nounit ) {
				// Temp = (1,0) / A[k,k] or (1,0) / conj(A[k,k])
				ia = oA + (k * sa1) + (k * sa2);
				if ( noconj ) {
					RSCRATCH[ 2 ] = Av[ ia ];
					RSCRATCH[ 3 ] = Av[ ia + 1 ];
				} else {
					RSCRATCH[ 2 ] = Av[ ia ];
					RSCRATCH[ 3 ] = -Av[ ia + 1 ];
				}
				cmplx.divAt( RSCRATCH, 4, CONE, 0, RSCRATCH, 2 );
				tempR = RSCRATCH[ 4 ];
				tempI = RSCRATCH[ 5 ];
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (k * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];

					// B[i,k] = temp * B[i,k]
					Bv[ ib ] = (tempR * br) - (tempI * bi);
					Bv[ ib + 1 ] = (tempR * bi) + (tempI * br);
				}
			}
			for ( j = 0; j < k; j++ ) {
				ia = oA + (j * sa1) + (k * sa2);
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				if ( ar !== 0.0 || ai !== 0.0 ) {
					if ( noconj ) {
						tempR = ar;
						tempI = ai;
					} else {
						// conj(A[j,k])
						tempR = ar;
						tempI = -ai;
					}
					for ( i = 0; i < M; i++ ) {
						ib = oB + (i * sb1) + (j * sb2);
						kb = oB + (i * sb1) + (k * sb2);
						br = Bv[ kb ];
						bi = Bv[ kb + 1 ];

						// B[i,j] -= temp * B[i,k]
						Bv[ ib ] -= (tempR * br) - (tempI * bi);
						Bv[ ib + 1 ] -= (tempR * bi) + (tempI * br);
					}
				}
			}
			// Scale column k by alpha
			if ( alphaR !== 1.0 || alphaI !== 0.0 ) {
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (k * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];

					// B[i,k] = alpha * B[i,k]
					Bv[ ib ] = (alphaR * br) - (alphaI * bi);
					Bv[ ib + 1 ] = (alphaR * bi) + (alphaI * br);
				}
			}
		}
	} else {
		// Right, Lower, Transpose/Conj-transpose
		for ( k = 0; k < N; k++ ) {
			if ( nounit ) {
				// Temp = (1,0) / A[k,k] or (1,0) / conj(A[k,k])
				ia = oA + (k * sa1) + (k * sa2);
				if ( noconj ) {
					RSCRATCH[ 2 ] = Av[ ia ];
					RSCRATCH[ 3 ] = Av[ ia + 1 ];
				} else {
					RSCRATCH[ 2 ] = Av[ ia ];
					RSCRATCH[ 3 ] = -Av[ ia + 1 ];
				}
				cmplx.divAt( RSCRATCH, 4, CONE, 0, RSCRATCH, 2 );
				tempR = RSCRATCH[ 4 ];
				tempI = RSCRATCH[ 5 ];
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (k * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];

					// B[i,k] = temp * B[i,k]
					Bv[ ib ] = (tempR * br) - (tempI * bi);
					Bv[ ib + 1 ] = (tempR * bi) + (tempI * br);
				}
			}
			for ( j = k + 1; j < N; j++ ) {
				ia = oA + (j * sa1) + (k * sa2);
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				if ( ar !== 0.0 || ai !== 0.0 ) {
					if ( noconj ) {
						tempR = ar;
						tempI = ai;
					} else {
						// conj(A[j,k])
						tempR = ar;
						tempI = -ai;
					}
					for ( i = 0; i < M; i++ ) {
						ib = oB + (i * sb1) + (j * sb2);
						kb = oB + (i * sb1) + (k * sb2);
						br = Bv[ kb ];
						bi = Bv[ kb + 1 ];

						// B[i,j] -= temp * B[i,k]
						Bv[ ib ] -= (tempR * br) - (tempI * bi);
						Bv[ ib + 1 ] -= (tempR * bi) + (tempI * br);
					}
				}
			}
			// Scale column k by alpha
			if ( alphaR !== 1.0 || alphaI !== 0.0 ) {
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (k * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];

					// B[i,k] = alpha * B[i,k]
					Bv[ ib ] = (alphaR * br) - (alphaI * bi);
					Bv[ ib + 1 ] = (alphaR * bi) + (alphaI * br);
				}
			}
		}
	}
}

/**
* Returns whether the diagonal of a folded complex triangular matrix holds an Inf or NaN part or a (0,0).
*
* ## Notes
*
* -   Without branches: sums `0*x` over the parts (NaN once a part is Inf or NaN) and keeps the least `|re|+|im|`.
*
* @private
* @param {NonNegativeInteger} MM - order of the triangle
* @param {Float64Array} Av - matrix (interleaved real and imaginary parts)
* @param {integer} ed - stride between diagonal entries (in doubles)
* @param {NonNegativeInteger} oa - index of the first diagonal entry (in doubles)
* @returns {boolean} boolean
*/
function badDiagonal( MM, Av, ed, oa ) {
	let nf = 0.0;
	let z = 1.0;
	let pa = oa;
	let ar;
	let ai;
	let i;
	for ( i = 0; i < MM; i++ ) {
		ar = Av[ pa ];
		ai = Av[ pa + 1 ];
		nf += ( 0.0 * ar ) + ( 0.0 * ai );
		z = minnum( z, Math.abs( ar ) + Math.abs( ai ) );
		pa += ed;
	}
	return ( nf !== nf || z === 0.0 );
}

/**
* Classifies the strict triangle of a folded complex triangular matrix.
*
* ## Notes
*
* -   `T[i,k]` is the complex entry at `Av[oa + i*ea1 + k*ea2]` (real part; imaginary part next), the `MM`-by-`MM`
*     upper-triangular folded operator; its strict triangle is `i < k`.
* -   Returns `2` when an entry has an Inf or NaN part, else `1` when one is (0,0), else `0`.
* -   Without branches: sums `0*x` over the parts (NaN once a part is Inf or NaN) and keeps the least `|re|+|im|`.
*
* @private
* @param {NonNegativeInteger} MM - order of the triangle
* @param {Float64Array} Av - matrix (interleaved real and imaginary parts)
* @param {integer} ea1 - row stride of the folded triangle (in doubles)
* @param {integer} ea2 - column stride of the folded triangle (in doubles)
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry (in doubles)
* @returns {integer} `2`, `1` or `0`
*/
function triangleState( MM, Av, ea1, ea2, oa ) {
	let nf = 0.0;
	let z = 1.0;
	let ar;
	let ai;
	let pa;
	let i;
	let k;
	for ( k = 1; k < MM; k++ ) {
		pa = oa + ( k * ea2 );
		for ( i = 0; i < k; i++ ) {
			ar = Av[ pa ];
			ai = Av[ pa + 1 ];
			nf += ( 0.0 * ar ) + ( 0.0 * ai );
			z = minnum( z, Math.abs( ar ) + Math.abs( ai ) );
			pa += ea1;
		}
	}
	if ( nf !== nf ) {
		return 2;
	}
	return ( z === 0.0 ) ? 1 : 0;
}

/**
* Returns whether a complex matrix holds an Inf or NaN part.
*
* ## Notes
*
* -   Sums `0*x` over the parts along the contiguous direction with two independent accumulators: `0*x` is a zero for
*     finite `x` and NaN for an Inf or NaN, so the sum is NaN exactly when some part is non-finite, in any order.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {Float64Array} Xv - matrix (interleaved real and imaginary parts)
* @param {integer} sx1 - stride of the first dimension (in doubles)
* @param {integer} sx2 - stride of the second dimension (in doubles)
* @param {NonNegativeInteger} ox - index offset (in doubles)
* @returns {boolean} boolean
*/
function hasNonFinite( M, N, Xv, sx1, sx2, ox ) {
	let s0 = 0.0;
	let s1 = 0.0;
	let n0;
	let n1;
	let s;
	let t;
	let p;
	let i;
	let j;
	if ( Math.abs( sx1 ) <= Math.abs( sx2 ) ) {
		n0 = M;
		n1 = N;
		s = sx1;
		t = sx2;
	} else {
		n0 = N;
		n1 = M;
		s = sx2;
		t = sx1;
	}
	for ( j = 0; j < n1; j++ ) {
		p = ox + ( j * t );
		for ( i = 0; i < n0; i++ ) {
			s0 += 0.0 * Xv[ p ];
			s1 += 0.0 * Xv[ p + 1 ];
			p += s;
		}
	}
	s0 += s1;
	return ( s0 - s0 !== 0.0 );
}

/**
* Returns whether a complex matrix holds a zero real or imaginary part.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {Float64Array} Xv - matrix (interleaved real and imaginary parts)
* @param {integer} sx1 - stride of the first dimension (in doubles)
* @param {integer} sx2 - stride of the second dimension (in doubles)
* @param {NonNegativeInteger} ox - index offset (in doubles)
* @returns {boolean} boolean
*/
function hasZeroPart( M, N, Xv, sx1, sx2, ox ) {
	let p;
	let i;
	let j;
	for ( j = 0; j < N; j++ ) {
		p = ox + ( j * sx2 );
		for ( i = 0; i < M; i++ ) {
			if ( Xv[ p ] === 0.0 || Xv[ p + 1 ] === 0.0 ) {
				return true;
			}
			p += sx1;
		}
	}
	return false;
}

/**
* Solves rows `nrows-1` down to `0` of one column of the folded system for `side = 'left'`, `transa = 'no-transpose'` in the reference's order, with its skip of a (0,0) solved entry.
*
* ## Notes
*
* -   The rows from `nrows` on hold their solution and rows below `nrows` their input. Each row starts from
*     `alpha*b` (or `b`), subtracts `x(l)*T(i,l)` for `l = MM-1` down to `i+1`, skipping a (0,0) `x(l)`
*     (`IF (B(K,J).NE.ZERO)`), and is divided by the diagonal unless it is (0,0) (the division is inside the skip).
*
* @private
* @param {NonNegativeInteger} nrows - number of rows to solve
* @param {NonNegativeInteger} MM - order of the folded triangle
* @param {Float64Array} Av - matrix (interleaved real and imaginary parts)
* @param {NonNegativeInteger} oa - index of the folded triangle's (0,0) entry (in doubles)
* @param {integer} ea1 - row stride of the folded triangle (in doubles)
* @param {integer} ea2 - column stride of the folded triangle (in doubles)
* @param {boolean} nounit - whether the diagonal is read
* @param {Float64Array} Bv - right-hand side (interleaved real and imaginary parts)
* @param {NonNegativeInteger} pc - index of the column's row 0 (in doubles)
* @param {integer} eb1 - row stride of the folded column (in doubles)
* @param {boolean} sB - whether `b` is scaled by alpha
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
*/
function finishColumn( nrows, MM, Av, oa, ea1, ea2, nounit, Bv, pc, eb1, sB, alphaR, alphaI ) {
	let tr;
	let ti;
	let xr;
	let xi;
	let ar;
	let ai;
	let pa;
	let pb;
	let p;
	let i;
	let l;
	for ( i = nrows - 1; i >= 0; i-- ) {
		p = pc + ( i * eb1 );
		xr = Bv[ p ];
		xi = Bv[ p + 1 ];
		if ( sB ) {
			tr = ( alphaR * xr ) - ( alphaI * xi );
			ti = ( alphaR * xi ) + ( alphaI * xr );
		} else {
			tr = xr;
			ti = xi;
		}
		pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
		pb = pc + ( ( MM - 1 ) * eb1 );
		for ( l = MM - 1; l > i; l-- ) {
			xr = Bv[ pb ];
			xi = Bv[ pb + 1 ];
			if ( xr !== 0.0 || xi !== 0.0 ) {
				ar = Av[ pa ];
				ai = Av[ pa + 1 ];
				tr -= ( xr * ar ) - ( xi * ai );
				ti -= ( xr * ai ) + ( xi * ar );
			}
			pa -= ea2;
			pb -= eb1;
		}
		if ( nounit && ( tr !== 0.0 || ti !== 0.0 ) ) {
			// The loop leaves pa at T(i,i):
			cmplx.divTo( CDIV, 0, tr, ti, Av[ pa ], Av[ pa + 1 ] );
			tr = CDIV[ 0 ];
			ti = CDIV[ 1 ];
		}
		Bv[ p ] = tr;
		Bv[ p + 1 ] = ti;
	}
}

/**
* Copies `MM`-by-`w` complex entries between a strided matrix and a contiguous buffer.
*
* @private
* @param {boolean} save - `true` copies the matrix into the buffer, `false` the buffer back into the matrix
* @param {NonNegativeInteger} MM - number of rows
* @param {NonNegativeInteger} w - number of columns
* @param {Float64Array} Xv - matrix (interleaved real and imaginary parts)
* @param {integer} sx1 - stride of the first dimension (in doubles)
* @param {integer} sx2 - stride of the second dimension (in doubles)
* @param {NonNegativeInteger} ox - index offset (in doubles)
* @param {Float64Array} buf - buffer of at least `2*MM*w` entries
*/
function copyBlock( save, MM, w, Xv, sx1, sx2, ox, buf ) {
	let pw = 0;
	let px;
	let i;
	let j;
	for ( j = 0; j < w; j++ ) {
		px = ox + ( j * sx2 );
		for ( i = 0; i < MM; i++ ) {
			if ( save ) {
				buf[ pw ] = Xv[ px ];
				buf[ pw + 1 ] = Xv[ px + 1 ];
			} else {
				Xv[ px ] = buf[ pw ];
				Xv[ px + 1 ] = buf[ pw + 1 ];
			}
			pw += 2;
			px += sx1;
		}
	}
}


// MAIN //

/**
* Solves one of the matrix equations op(A)·X = α·B, or X·op(A) = α·B.
*
* where alpha is a complex scalar, X and B are M-by-N complex matrices,
* A is a unit or non-unit, upper or lower triangular complex matrix, and
* op(A) is one of A, A**T, or A**H. The matrix X is overwritten on B.
*
* ## Notes
*
* -   Blocked substitution with a 2x2 complex register-tiled update kernel.
*     All twelve (side, uplo, transa) structural combinations are folded into a
*     single upper-triangular backward-substitution kernel via effective
*     strides plus a conjugation sign `cs`: `side='right'` transposes the whole
*     problem (`X*op(A) = alpha*B` is `op(A)^T*X^T = alpha*B^T`), `transa` swaps
*     A's strides (and, for `A**H`, sets `cs=-1` so A is read conjugated), and
*     an effectively lower-triangular system is index-reversed into an upper one
*     by negating strides and shifting offsets. Rows are solved in 2-row blocks
*     from the bottom up; for each block and each pair of columns of B the
*     update over already-solved rows is accumulated in complex registers
*     starting from `alpha*b`, one term at a time from the far end toward the
*     diagonal, as the reference does, then the 2x2 triangular corner is
*     solved. Results are bit-identical to the reference BLAS (ticket 0133),
*     except on the two folded branches that sum outward from the diagonal,
*     (left, lower, transpose or conjugate-transpose) and (right, lower,
*     no-transpose): they keep the 2x2 tile's order (each update summed from
*     zero toward the far end, then subtracted), since the reference's order
*     there admits only a one-row kernel, measured 3.4-7.6% slower at n = 512.
*     The divergence is rounding only: they save each block's input as they
*     read it and solve a block whose result has a zero part again in the
*     reference's order, so zero results keep the reference's signs.
* -   With `side='right'` and a transpose, the solve uses the unscaled B and
*     each solved block is scaled by `alpha` afterwards, as the reference does.
* -   Divisions use the reference's complex division (`cmplx.divTo`);
*     `side='left'` divides by the diagonal directly and `side='right'`
*     multiplies by the reciprocal `1/A(j,j)`, each matching the reference form
*     for that orientation. The unit diagonal is never read when
*     `diag='unit'`; only the stored triangle is read; A is never written.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'` (upper or lower triangular)
* @param {TransposeOperation} transa - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {Complex128} alpha - complex scalar multiplier for B
* @param {Complex128Array} A - complex triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (in complex elements)
* @param {Complex128Array} B - input/output complex matrix (overwritten with X)
* @param {integer} strideB1 - stride of the first dimension of B (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (in complex elements)
* @param {NonNegativeInteger} offsetB - index offset for B (in complex elements)
* @returns {Complex128Array} `B`
*/
function ztrsm( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ) {
	// Complex accumulators for the 2x2 update tile (8 doubles):
	let c00r, c00i, c01r, c01i, c10r, c10i, c11r, c11i, a0r, a0i, a1r, a1i, b0r;
	let b0i, b1r, b1i, eupper, cs, ea1, ea2, eb1, eb2, oa, ob, MM, NN, d0r = NaN, d0i = NaN;
	let d1r = NaN, d1i = NaN, r0r = NaN, r0i = NaN, r1r = NaN, r1i = NaN, u01r, u01i, x0r, x0i, x1r, x1i, t0r, t0i;
	let t1r, t1i, xr, xi, ar, ai, br, bi, pa0, pa1, pb0, pb1, pdT, pdB, pu, pbT;
	let pbB, pa, pb, pk, pl, kl, i0, i, j, l, state, ref, zmode, w, pj, i1, sa, sbb, fin0, fin1, zhit;

	if ( M === 0 || N === 0 ) {
		return B;
	}

	const alphaR = real( alpha );
	const alphaI = imag( alpha );

	const Av = reinterpret( A, 0 );
	const Bv = reinterpret( B, 0 );

	const sA1 = strideA1 * 2;
	const sA2 = strideA2 * 2;
	const sB1 = strideB1 * 2;
	const sB2 = strideB2 * 2;
	oa = offsetA * 2;
	ob = offsetB * 2;

	// When alpha == 0, set B to zero (reference special path, exact):
	if ( alphaR === 0.0 && alphaI === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < M; i++ ) {
				pb = ob + ( i * sB1 ) + ( j * sB2 );
				Bv[ pb ] = 0.0;
				Bv[ pb + 1 ] = 0.0;
			}
		}
		return B;
	}

	const nounit = ( diag === 'non-unit' );
	const useRecip = ( side === 'right' );
	const verify = ( side === 'left' ); // check the first column block's result

	// The reference scales B by alpha only when alpha != (1,0) (IF (ALPHA.NE.ONE)),
	// except on the left with a transpose, where TEMP = ALPHA*B(I,J) always:
	// (1,0)*(Inf,0) is (Inf,NaN), so the scaling is skipped the same way.
	const scaleB = ( alphaR !== 1.0 || alphaI !== 0.0 || ( side === 'left' && transa !== 'no-transpose' ) );

	// Fold the twelve (side, uplo, transa) combinations into one upper-
	// triangular solve T*Y = alpha*B' where T[i,k] reads A at
	// oa + i*ea1 + k*ea2 with imaginary part scaled by cs (cs=-1 conjugates):
	cs = ( transa === 'conjugate-transpose' ) ? -1.0 : 1.0;
	if ( side === 'left' ) {
		MM = M;
		NN = N;
		eb1 = sB1;
		eb2 = sB2;
		if ( transa === 'no-transpose' ) {
			ea1 = sA1;
			ea2 = sA2;
			eupper = ( uplo === 'upper' );
		} else if ( transa === 'transpose' ) {
			ea1 = sA2;
			ea2 = sA1;
			eupper = ( uplo !== 'upper' );
		} else { // conjugate-transpose
			ea1 = sA2;
			ea2 = sA1;
			eupper = ( uplo !== 'upper' );
		}
	} else {
		// X*op(A) = alpha*B  <=>  op(A)^T * X^T = alpha * B^T
		MM = N;
		NN = M;
		eb1 = sB2;
		eb2 = sB1;
		if ( transa === 'no-transpose' ) {
			ea1 = sA2;
			ea2 = sA1;
			eupper = ( uplo !== 'upper' );
		} else if ( transa === 'transpose' ) {
			ea1 = sA1;
			ea2 = sA2;
			eupper = ( uplo === 'upper' );
		} else { // conjugate-transpose -> effective operator conj(A)
			ea1 = sA1;
			ea2 = sA2;
			eupper = ( uplo === 'upper' );
		}
	}

	if ( !eupper ) {
		// Reverse row/column order to relabel the lower-triangular system as
		// an upper-triangular one (pure index relabeling):
		oa += ( MM - 1 ) * ( ea1 + ea2 );
		ea1 = -ea1;
		ea2 = -ea2;
		ob += ( MM - 1 ) * eb1;
		eb1 = -eb1;
	}

	const rem = MM % 2;
	const nb = NN - ( NN % 2 );

	// Zero skips (ticket 0156): the reference skips an update whose multiplier
	// is (0,0) (`IF (B(K,J).NE.ZERO)` on the left with no transpose, with the
	// division by the diagonal inside the skip; `IF (A(K,J).NE.ZERO)` on the
	// right). The tiled path below multiplies anyway, which changes the result
	// only when the other factor has an Inf or NaN part (0*Inf = NaN) or a
	// skipped division is by (0,0). Such calls run the reference order instead:
	//
	// -   a non-finite alpha;
	// -   an Inf or NaN part or a (0,0) on a non-unit diagonal (scanned up front
	//     for every order: B / Inf is a finite (0,0) that no later check sees);
	// -   on the right, an Inf or NaN part in the strict triangle of A, or a
	//     (0,0) there together with an Inf or NaN in B (A's strict triangle is
	//     scanned, B only when it holds a (0,0));
	// -   on the left, a non-finite result in the first column block solved.
	//     That block reads the whole strict triangle, and an Inf or NaN there or
	//     in the block's input always reaches its result, so the block's input
	//     is saved, and restored before the reference order runs.
	ref = false;
	state = 0;
	if ( alphaR - alphaR !== 0.0 || alphaI - alphaI !== 0.0 || ( nounit && badDiagonal( MM, Av, ea1 + ea2, oa ) ) ) {
		ref = true;
	} else if ( !verify ) {
		state = triangleState( MM, Av, ea1, ea2, oa );
		ref = ( state === 2 || ( state === 1 && hasNonFinite( M, N, Bv, sB1, sB2, offsetB * 2 ) ) );
	}
	if ( ref ) {
		referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
		return B;
	}
	const left = ( side === 'left' );
	const notrans = ( transa === 'no-transpose' );

	// (L,T/C,L) and (R,N,L) sum outward from the diagonal; they keep the 2x2
	// tile's order (ticket 0133, see the Notes above):
	const asc = ( uplo !== 'upper' && left !== notrans );

	// Right side, transpose: the reference solves with the unscaled B and
	// applies ALPHA to each solved column (IF (ALPHA.NE.ONE) B(I,K) = ALPHA*B(I,K)):
	const rtPost = ( !left && !notrans );
	const sB = ( scaleB && !rtPost );
	const scaleAfter = ( rtPost && ( alphaR !== 1.0 || alphaI !== 0.0 ) );

	// A term the reference skips adds a zero, so with finite data it decides at
	// most the sign of a zero part of a result. On the left with no transpose
	// (zmode 2) the skipped multiplier is a solved entry: the tiles stop at the
	// first (0,0) result and finishColumn solves the rest of the two columns
	// with the skips. On the right with a (0,0) in A's strict triangle
	// (zmode 1), a column block whose result has a zero part is solved again
	// in the reference order from its saved input. The outward branches
	// (zmode 3) sum in another order than the reference's (ticket 0133),
	// which decides the sign of a zero result too: they save each block's
	// input as they read it, flag a zero part as they write, and solve a
	// flagged block again in the reference order. A result with no zero part
	// differs from the reference's in rounding only.
	zmode = 0;
	if ( left && notrans ) {
		zmode = 2;
	} else if ( asc ) {
		zmode = 3;
	} else if ( !left && state === 1 ) {
		zmode = 1;
	}

	for ( j = 0; j < NN; j += w ) {
		w = ( j < nb ) ? 2 : 1;
		pj = ob + ( j * eb2 );
		if ( zmode === 1 || zmode === 3 || ( verify && j === 0 ) ) {
			if ( SAVE.length < 2 * MM * w ) {
				SAVE = new Float64Array( 2 * MM * w );
			}
			if ( zmode !== 3 ) {
				copyBlock( true, MM, w, Bv, eb1, eb2, pj, SAVE );
			}
		}
		zhit = false;
		if ( w === 2 ) {
			fin0 = rem;
			fin1 = rem;
			if ( asc ) {
				for ( i0 = MM - 2; i0 >= rem; i0 -= 2 ) {
					// Accumulate the update over already-solved rows [i0+2, MM) with a
					// 2x2 complex register tile:
					c00r = 0.0; c00i = 0.0; c01r = 0.0; c01i = 0.0;
					c10r = 0.0; c10i = 0.0; c11r = 0.0; c11i = 0.0;

					kl = MM - i0 - 2;
					pa0 = oa + ( i0 * ea1 ) + ( ( i0 + 2 ) * ea2 );
					pa1 = pa0 + ea1;
					pb0 = ob + ( ( i0 + 2 ) * eb1 ) + ( j * eb2 );
					pb1 = pb0 + eb2;

					for ( l = 0; l < kl; l++ ) {
						pk = l * ea2;
						a0r = Av[ pa0 + pk ]; a0i = cs * Av[ pa0 + pk + 1 ];
						a1r = Av[ pa1 + pk ]; a1i = cs * Av[ pa1 + pk + 1 ];
						pl = l * eb1;
						b0r = Bv[ pb0 + pl ]; b0i = Bv[ pb0 + pl + 1 ];
						b1r = Bv[ pb1 + pl ]; b1i = Bv[ pb1 + pl + 1 ];
						c00r += ( a0r * b0r ) - ( a0i * b0i ); c00i += ( a0r * b0i ) + ( a0i * b0r );
						c01r += ( a0r * b1r ) - ( a0i * b1i ); c01i += ( a0r * b1i ) + ( a0i * b1r );
						c10r += ( a1r * b0r ) - ( a1i * b0i ); c10i += ( a1r * b0i ) + ( a1i * b0r );
						c11r += ( a1r * b1r ) - ( a1i * b1i ); c11i += ( a1r * b1i ) + ( a1i * b1r );
					}

					// Read the 2x2 upper-triangular corner (conjugated via cs):
					pdT = oa + ( i0 * ( ea1 + ea2 ) );
					pdB = pdT + ea1 + ea2;
					pu = oa + ( i0 * ea1 ) + ( ( i0 + 1 ) * ea2 );
					u01r = Av[ pu ]; u01i = cs * Av[ pu + 1 ];
					if ( nounit ) {
						d1r = Av[ pdB ]; d1i = cs * Av[ pdB + 1 ];
						d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
						if ( useRecip ) {
							cmplx.divTo( CDIV, 0, 1.0, 0.0, d1r, d1i ); r1r = CDIV[ 0 ]; r1i = CDIV[ 1 ];
							cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
						}
					}

					pbT = ob + ( i0 * eb1 ) + ( j * eb2 );
					pbB = pbT + eb1;

					// --- column j (col 0) ---
					b1r = Bv[ pbB ]; b1i = Bv[ pbB + 1 ];
					pk = 2 * ( i0 + 1 );
					SAVE[ pk ] = b1r; SAVE[ pk + 1 ] = b1i;
					if ( scaleB ) {
						xr = ( alphaR * b1r ) - ( alphaI * b1i );
						b1i = ( alphaR * b1i ) + ( alphaI * b1r );
						b1r = xr;
					}
					xr = b1r - c10r;
					xi = b1i - c10i;
					if ( nounit ) {
						if ( useRecip ) {
							x1r = ( xr * r1r ) - ( xi * r1i );
							x1i = ( xr * r1i ) + ( xi * r1r );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d1r, d1i ); x1r = CDIV[ 0 ]; x1i = CDIV[ 1 ];
						}
					} else {
						x1r = xr; x1i = xi;
					}
					b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
					SAVE[ pk - 2 ] = b0r; SAVE[ pk - 1 ] = b0i;
					if ( scaleB ) {
						xr = ( alphaR * b0r ) - ( alphaI * b0i );
						b0i = ( alphaR * b0i ) + ( alphaI * b0r );
						b0r = xr;
					}
					xr = b0r - c00r - ( ( u01r * x1r ) - ( u01i * x1i ) );
					xi = b0i - c00i - ( ( u01r * x1i ) + ( u01i * x1r ) );
					if ( nounit ) {
						if ( useRecip ) {
							x0r = ( xr * r0r ) - ( xi * r0i );
							x0i = ( xr * r0i ) + ( xi * r0r );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d0r, d0i ); x0r = CDIV[ 0 ]; x0i = CDIV[ 1 ];
						}
					} else {
						x0r = xr; x0i = xi;
					}
					if ( x0r === 0.0 || x0i === 0.0 || x1r === 0.0 || x1i === 0.0 ) {
						zhit = true;
					}
					Bv[ pbT ] = x0r; Bv[ pbT + 1 ] = x0i;
					Bv[ pbB ] = x1r; Bv[ pbB + 1 ] = x1i;

					// --- column j+1 (col 1) ---
					pbT += eb2; pbB += eb2;
					b1r = Bv[ pbB ]; b1i = Bv[ pbB + 1 ];
					pk += 2 * MM;
					SAVE[ pk ] = b1r; SAVE[ pk + 1 ] = b1i;
					if ( scaleB ) {
						xr = ( alphaR * b1r ) - ( alphaI * b1i );
						b1i = ( alphaR * b1i ) + ( alphaI * b1r );
						b1r = xr;
					}
					xr = b1r - c11r;
					xi = b1i - c11i;
					if ( nounit ) {
						if ( useRecip ) {
							x1r = ( xr * r1r ) - ( xi * r1i );
							x1i = ( xr * r1i ) + ( xi * r1r );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d1r, d1i ); x1r = CDIV[ 0 ]; x1i = CDIV[ 1 ];
						}
					} else {
						x1r = xr; x1i = xi;
					}
					b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
					SAVE[ pk - 2 ] = b0r; SAVE[ pk - 1 ] = b0i;
					if ( scaleB ) {
						xr = ( alphaR * b0r ) - ( alphaI * b0i );
						b0i = ( alphaR * b0i ) + ( alphaI * b0r );
						b0r = xr;
					}
					xr = b0r - c01r - ( ( u01r * x1r ) - ( u01i * x1i ) );
					xi = b0i - c01i - ( ( u01r * x1i ) + ( u01i * x1r ) );
					if ( nounit ) {
						if ( useRecip ) {
							x0r = ( xr * r0r ) - ( xi * r0i );
							x0i = ( xr * r0i ) + ( xi * r0r );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d0r, d0i ); x0r = CDIV[ 0 ]; x0i = CDIV[ 1 ];
						}
					} else {
						x0r = xr; x0i = xi;
					}
					if ( x0r === 0.0 || x0i === 0.0 || x1r === 0.0 || x1i === 0.0 ) {
						zhit = true;
					}
					Bv[ pbT ] = x0r; Bv[ pbT + 1 ] = x0i;
					Bv[ pbB ] = x1r; Bv[ pbB + 1 ] = x1i;
				}
			} else {
				// Rows i0, i0+1 for columns j, j+1, each sum from alpha*b over the
				// solved rows far to near (l = MM-1 down to i0+2), then the corner:
				for ( i0 = MM - 2; i0 >= rem; i0 -= 2 ) {
					pbT = ob + ( i0 * eb1 ) + ( j * eb2 );
					pbB = pbT + eb1;
					b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
					b1r = Bv[ pbB ]; b1i = Bv[ pbB + 1 ];
					if ( sB ) {
						c00r = ( alphaR * b0r ) - ( alphaI * b0i ); c00i = ( alphaR * b0i ) + ( alphaI * b0r );
						c10r = ( alphaR * b1r ) - ( alphaI * b1i ); c10i = ( alphaR * b1i ) + ( alphaI * b1r );
					} else {
						c00r = b0r; c00i = b0i; c10r = b1r; c10i = b1i;
					}
					b0r = Bv[ pbT + eb2 ]; b0i = Bv[ pbT + eb2 + 1 ];
					b1r = Bv[ pbB + eb2 ]; b1i = Bv[ pbB + eb2 + 1 ];
					if ( sB ) {
						c01r = ( alphaR * b0r ) - ( alphaI * b0i ); c01i = ( alphaR * b0i ) + ( alphaI * b0r );
						c11r = ( alphaR * b1r ) - ( alphaI * b1i ); c11i = ( alphaR * b1i ) + ( alphaI * b1r );
					} else {
						c01r = b0r; c01i = b0i; c11r = b1r; c11i = b1i;
					}

					// Solved rows, far end first: l = MM-1 down to i0+2.
					kl = MM - i0 - 2;
					pa0 = oa + ( i0 * ea1 ) + ( ( MM - 1 ) * ea2 );
					pa1 = pa0 + ea1;
					pb0 = ob + ( ( MM - 1 ) * eb1 ) + ( j * eb2 );
					pb1 = pb0 + eb2;
					for ( l = 0; l < kl; l++ ) {
						pk = l * ea2;
						a0r = Av[ pa0 - pk ]; a0i = cs * Av[ pa0 - pk + 1 ];
						a1r = Av[ pa1 - pk ]; a1i = cs * Av[ pa1 - pk + 1 ];
						pl = l * eb1;
						b0r = Bv[ pb0 - pl ]; b0i = Bv[ pb0 - pl + 1 ];
						b1r = Bv[ pb1 - pl ]; b1i = Bv[ pb1 - pl + 1 ];
						c00r -= ( a0r * b0r ) - ( a0i * b0i ); c00i -= ( a0r * b0i ) + ( a0i * b0r );
						c01r -= ( a0r * b1r ) - ( a0i * b1i ); c01i -= ( a0r * b1i ) + ( a0i * b1r );
						c10r -= ( a1r * b0r ) - ( a1i * b0i ); c10i -= ( a1r * b0i ) + ( a1i * b0r );
						c11r -= ( a1r * b1r ) - ( a1i * b1i ); c11i -= ( a1r * b1i ) + ( a1i * b1r );
					}

					pdT = oa + ( i0 * ( ea1 + ea2 ) );
					pdB = pdT + ea1 + ea2;
					pu = oa + ( i0 * ea1 ) + ( ( i0 + 1 ) * ea2 );
					u01r = Av[ pu ]; u01i = cs * Av[ pu + 1 ];
					if ( nounit ) {
						d1r = Av[ pdB ]; d1i = cs * Av[ pdB + 1 ];
						d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
						if ( useRecip ) {
							cmplx.divTo( CDIV, 0, 1.0, 0.0, d1r, d1i ); r1r = CDIV[ 0 ]; r1i = CDIV[ 1 ];
							cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
						}
					}
					// Column j:
					xr = c10r; xi = c10i;
					if ( nounit ) {
						if ( useRecip ) {
							x1r = ( r1r * xr ) - ( r1i * xi ); x1i = ( r1r * xi ) + ( r1i * xr );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d1r, d1i ); x1r = CDIV[ 0 ]; x1i = CDIV[ 1 ];
						}
					} else {
						x1r = xr; x1i = xi;
					}
					xr = c00r - ( ( u01r * x1r ) - ( u01i * x1i ) );
					xi = c00i - ( ( u01r * x1i ) + ( u01i * x1r ) );
					if ( nounit ) {
						if ( useRecip ) {
							x0r = ( r0r * xr ) - ( r0i * xi ); x0i = ( r0r * xi ) + ( r0i * xr );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d0r, d0i ); x0r = CDIV[ 0 ]; x0i = CDIV[ 1 ];
						}
					} else {
						x0r = xr; x0i = xi;
					}
					if ( zmode === 2 && ( ( x0r === 0.0 && x0i === 0.0 ) || ( x1r === 0.0 && x1i === 0.0 ) ) ) {
						fin0 = i0 + 2; // a (0,0) multiplier: finish both columns with the skips
						fin1 = i0 + 2;
						break;
					}
					Bv[ pbT ] = x0r; Bv[ pbT + 1 ] = x0i;
					Bv[ pbB ] = x1r; Bv[ pbB + 1 ] = x1i;
					// Column j+1:
					pbT += eb2; pbB += eb2;
					xr = c11r; xi = c11i;
					if ( nounit ) {
						if ( useRecip ) {
							x1r = ( r1r * xr ) - ( r1i * xi ); x1i = ( r1r * xi ) + ( r1i * xr );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d1r, d1i ); x1r = CDIV[ 0 ]; x1i = CDIV[ 1 ];
						}
					} else {
						x1r = xr; x1i = xi;
					}
					xr = c01r - ( ( u01r * x1r ) - ( u01i * x1i ) );
					xi = c01i - ( ( u01r * x1i ) + ( u01i * x1r ) );
					if ( nounit ) {
						if ( useRecip ) {
							x0r = ( r0r * xr ) - ( r0i * xi ); x0i = ( r0r * xi ) + ( r0i * xr );
						} else {
							cmplx.divTo( CDIV, 0, xr, xi, d0r, d0i ); x0r = CDIV[ 0 ]; x0i = CDIV[ 1 ];
						}
					} else {
						x0r = xr; x0i = xi;
					}
					if ( zmode === 2 && ( ( x0r === 0.0 && x0i === 0.0 ) || ( x1r === 0.0 && x1i === 0.0 ) ) ) {
						fin0 = i0; // column j holds its rows from i0 on
						fin1 = i0 + 2;
						break;
					}
					Bv[ pbT ] = x0r; Bv[ pbT + 1 ] = x0i;
					Bv[ pbB ] = x1r; Bv[ pbB + 1 ] = x1i;
				}
			}

			// The rows left: with no transpose on the left, the reference's
			// order with its skips; else the odd top row (rem = 1), one row at a
			// time, two columns:
			if ( zmode === 2 ) {
				finishColumn( fin0, MM, Av, oa, ea1, ea2, nounit, Bv, pj, eb1, sB, alphaR, alphaI );
				finishColumn( fin1, MM, Av, oa, ea1, ea2, nounit, Bv, pj + eb2, eb1, sB, alphaR, alphaI );
			} else {
				i1 = rem;
				for ( i = i1 - 1; i >= 0; i-- ) {
					pbT = ob + ( i * eb1 ) + ( j * eb2 );
					b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
					b1r = Bv[ pbT + eb2 ]; b1i = Bv[ pbT + eb2 + 1 ];
					if ( sB ) {
						t0r = ( alphaR * b0r ) - ( alphaI * b0i ); t0i = ( alphaR * b0i ) + ( alphaI * b0r );
						t1r = ( alphaR * b1r ) - ( alphaI * b1i ); t1i = ( alphaR * b1i ) + ( alphaI * b1r );
					} else {
						t0r = b0r; t0i = b0i; t1r = b1r; t1i = b1i;
					}
					if ( asc ) {
						pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
						pb = ob + ( ( i + 1 ) * eb1 ) + ( j * eb2 );
						sa = ea2;
						sbb = eb1;
						pk = 2 * i;
						SAVE[ pk ] = b0r; SAVE[ pk + 1 ] = b0i;
						pk += 2 * MM;
						SAVE[ pk ] = b1r; SAVE[ pk + 1 ] = b1i;
					} else {
						pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
						pb = ob + ( ( MM - 1 ) * eb1 ) + ( j * eb2 );
						sa = -ea2;
						sbb = -eb1;
					}
					for ( l = i + 1; l < MM; l++ ) {
						ar = Av[ pa ]; ai = cs * Av[ pa + 1 ];
						pa += sa;
						br = Bv[ pb ]; bi = Bv[ pb + 1 ];
						t0r -= ( ar * br ) - ( ai * bi ); t0i -= ( ar * bi ) + ( ai * br );
						br = Bv[ pb + eb2 ]; bi = Bv[ pb + eb2 + 1 ];
						t1r -= ( ar * br ) - ( ai * bi ); t1i -= ( ar * bi ) + ( ai * br );
						pb += sbb;
					}
					if ( nounit ) {
						pdT = oa + ( i * ( ea1 + ea2 ) );
						d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
						if ( useRecip ) {
							cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
							xr = t0r; xi = t0i;
							t0r = ( r0r * xr ) - ( r0i * xi ); t0i = ( r0r * xi ) + ( r0i * xr );
							xr = t1r; xi = t1i;
							t1r = ( r0r * xr ) - ( r0i * xi ); t1i = ( r0r * xi ) + ( r0i * xr );
						} else {
							cmplx.divTo( CDIV, 0, t0r, t0i, d0r, d0i ); t0r = CDIV[ 0 ]; t0i = CDIV[ 1 ];
							cmplx.divTo( CDIV, 0, t1r, t1i, d0r, d0i ); t1r = CDIV[ 0 ]; t1i = CDIV[ 1 ];
						}
					}
					if ( t0r === 0.0 || t0i === 0.0 || t1r === 0.0 || t1i === 0.0 ) {
						zhit = true;
					}
					Bv[ pbT ] = t0r; Bv[ pbT + 1 ] = t0i;
					Bv[ pbT + eb2 ] = t1r; Bv[ pbT + eb2 + 1 ] = t1i;
				}
			}
		} else {
			// The odd last column:
			if ( zmode === 2 ) {
				finishColumn( MM, MM, Av, oa, ea1, ea2, nounit, Bv, pj, eb1, sB, alphaR, alphaI );
			} else {
				for ( i = MM - 1; i >= 0; i-- ) {
					pbT = ob + ( i * eb1 ) + ( j * eb2 );
					b0r = Bv[ pbT ]; b0i = Bv[ pbT + 1 ];
					if ( sB ) {
						t0r = ( alphaR * b0r ) - ( alphaI * b0i ); t0i = ( alphaR * b0i ) + ( alphaI * b0r );
					} else {
						t0r = b0r; t0i = b0i;
					}
					if ( asc ) {
						pa = oa + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
						pb = ob + ( ( i + 1 ) * eb1 ) + ( j * eb2 );
						sa = ea2;
						sbb = eb1;
						SAVE[ 2 * i ] = b0r; SAVE[ ( 2 * i ) + 1 ] = b0i;
					} else {
						pa = oa + ( i * ea1 ) + ( ( MM - 1 ) * ea2 );
						pb = ob + ( ( MM - 1 ) * eb1 ) + ( j * eb2 );
						sa = -ea2;
						sbb = -eb1;
					}
					for ( l = i + 1; l < MM; l++ ) {
						ar = Av[ pa ]; ai = cs * Av[ pa + 1 ];
						pa += sa;
						br = Bv[ pb ]; bi = Bv[ pb + 1 ];
						t0r -= ( ar * br ) - ( ai * bi );
						t0i -= ( ar * bi ) + ( ai * br );
						pb += sbb;
					}
					if ( nounit ) {
						pdT = oa + ( i * ( ea1 + ea2 ) );
						d0r = Av[ pdT ]; d0i = cs * Av[ pdT + 1 ];
						if ( useRecip ) {
							cmplx.divTo( CDIV, 0, 1.0, 0.0, d0r, d0i ); r0r = CDIV[ 0 ]; r0i = CDIV[ 1 ];
							xr = t0r; xi = t0i;
							t0r = ( r0r * xr ) - ( r0i * xi ); t0i = ( r0r * xi ) + ( r0i * xr );
						} else {
							cmplx.divTo( CDIV, 0, t0r, t0i, d0r, d0i ); t0r = CDIV[ 0 ]; t0i = CDIV[ 1 ];
						}
					}
					if ( t0r === 0.0 || t0i === 0.0 ) {
						zhit = true;
					}
					Bv[ pbT ] = t0r; Bv[ pbT + 1 ] = t0i;
				}
			}
		}
		if ( scaleAfter ) {
			for ( l = 0; l < w; l++ ) {
				pb = pj + ( l * eb2 );
				for ( i = 0; i < MM; i++ ) {
					br = Bv[ pb ]; bi = Bv[ pb + 1 ];
					Bv[ pb ] = ( alphaR * br ) - ( alphaI * bi );
					Bv[ pb + 1 ] = ( alphaR * bi ) + ( alphaI * br );
					pb += eb1;
				}
			}
		}
		if ( verify && j === 0 && hasNonFinite( MM, w, Bv, eb1, eb2, ob ) ) {
			// Restore the first block's input and solve in the reference order:
			copyBlock( false, MM, w, Bv, eb1, eb2, ob, SAVE );
			referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
			return B;
		}
		if ( ( zmode === 3 && zhit ) || ( zmode === 1 && hasZeroPart( MM, w, Bv, eb1, eb2, pj ) ) ) {
			// Columns (left) or rows (right) j to j+w-1 of B:
			copyBlock( false, MM, w, Bv, eb1, eb2, pj, SAVE );
			if ( left ) {
				referenceOrder( side, uplo, transa, diag, M, w, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + ( j * strideB2 ) ); // eslint-disable-line max-len
			} else {
				referenceOrder( side, uplo, transa, diag, w, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + ( j * strideB1 ) ); // eslint-disable-line max-len
			}
		}
	}
	return B;
}


// EXPORTS //

export default ztrsm;
