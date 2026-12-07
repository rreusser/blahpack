/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-depth, max-len, max-lines, max-lines-per-function, max-params, max-statements */

// MODULES //

import { reinterpret, real, imag } from '../../../util.js';


// FUNCTIONS //

/**
* Computes B = α·op(A)·B or B = α·B·op(A) in the reference's order, with its skips (`IF (B(K,J).NE.ZERO)`,
* `IF (A(K,J).NE.ZERO)`, `IF (TEMP.NE.ONE)`).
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
	const noconj = ( transa === 'transpose' );
	const nounit = ( diag === 'non-unit' );
	const upper = ( uplo === 'upper' );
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
	let tempR;
	let tempI;
	let ia;
	let ib;
	let jb;
	let kb;
	let ar;
	let ai;
	let br;
	let bi;
	let tr;
	let ti;
	let i;
	let j;
	let k;

	if ( side === 'left' ) {
		if ( transa === 'no-transpose' ) {
			if ( upper ) {
				for ( j = 0; j < N; j++ ) {
					for ( k = 0; k < M; k++ ) {
						kb = oB + (k * sb1) + (j * sb2);
						br = Bv[ kb ];
						bi = Bv[ kb + 1 ];
						if ( br !== 0.0 || bi !== 0.0 ) {
							tempR = (alphaR * br) - (alphaI * bi);
							tempI = (alphaR * bi) + (alphaI * br);
							for ( i = 0; i < k; i++ ) {
								ib = oB + (i * sb1) + (j * sb2);
								ia = oA + (i * sa1) + (k * sa2);
								ar = Av[ ia ];
								ai = Av[ ia + 1 ];
								Bv[ ib ] += (tempR * ar) - (tempI * ai);
								Bv[ ib + 1 ] += (tempR * ai) + (tempI * ar);
							}
							if ( nounit ) {
								ia = oA + (k * sa1) + (k * sa2);
								ar = Av[ ia ];
								ai = Av[ ia + 1 ];
								Bv[ kb ] = (tempR * ar) - (tempI * ai);
								Bv[ kb + 1 ] = (tempR * ai) + (tempI * ar);
							} else {
								Bv[ kb ] = tempR;
								Bv[ kb + 1 ] = tempI;
							}
						}
					}
				}
			} else {
				for ( j = 0; j < N; j++ ) {
					for ( k = M - 1; k >= 0; k-- ) {
						kb = oB + (k * sb1) + (j * sb2);
						br = Bv[ kb ];
						bi = Bv[ kb + 1 ];
						if ( br !== 0.0 || bi !== 0.0 ) {
							tempR = (alphaR * br) - (alphaI * bi);
							tempI = (alphaR * bi) + (alphaI * br);
							Bv[ kb ] = tempR;
							Bv[ kb + 1 ] = tempI;
							if ( nounit ) {
								ia = oA + (k * sa1) + (k * sa2);
								ar = Av[ ia ];
								ai = Av[ ia + 1 ];
								Bv[ kb ] = (tempR * ar) - (tempI * ai);
								Bv[ kb + 1 ] = (tempR * ai) + (tempI * ar);
							}
							for ( i = k + 1; i < M; i++ ) {
								ib = oB + (i * sb1) + (j * sb2);
								ia = oA + (i * sa1) + (k * sa2);
								ar = Av[ ia ];
								ai = Av[ ia + 1 ];
								Bv[ ib ] += (tempR * ar) - (tempI * ai);
								Bv[ ib + 1 ] += (tempR * ai) + (tempI * ar);
							}
						}
					}
				}
			}
		} else if ( upper ) {
			for ( j = 0; j < N; j++ ) {
				for ( i = M - 1; i >= 0; i-- ) {
					ib = oB + (i * sb1) + (j * sb2);
					tempR = Bv[ ib ];
					tempI = Bv[ ib + 1 ];
					if ( noconj ) {
						if ( nounit ) {
							ia = oA + (i * sa1) + (i * sa2);
							ar = Av[ ia ];
							ai = Av[ ia + 1 ];
							tr = (tempR * ar) - (tempI * ai);
							ti = (tempR * ai) + (tempI * ar);
							tempR = tr;
							tempI = ti;
						}
						for ( k = 0; k < i; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = Av[ ia + 1 ];
							tempR += (ar * Bv[ kb ]) - (ai * Bv[ kb + 1 ]);
							tempI += (ar * Bv[ kb + 1 ]) + (ai * Bv[ kb ]);
						}
					} else {
						if ( nounit ) {
							ia = oA + (i * sa1) + (i * sa2);
							ar = Av[ ia ];
							ai = -Av[ ia + 1 ];
							tr = (tempR * ar) - (tempI * ai);
							ti = (tempR * ai) + (tempI * ar);
							tempR = tr;
							tempI = ti;
						}
						for ( k = 0; k < i; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = -Av[ ia + 1 ];
							tempR += (ar * Bv[ kb ]) - (ai * Bv[ kb + 1 ]);
							tempI += (ar * Bv[ kb + 1 ]) + (ai * Bv[ kb ]);
						}
					}
					Bv[ ib ] = (alphaR * tempR) - (alphaI * tempI);
					Bv[ ib + 1 ] = (alphaR * tempI) + (alphaI * tempR);
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (j * sb2);
					tempR = Bv[ ib ];
					tempI = Bv[ ib + 1 ];
					if ( noconj ) {
						if ( nounit ) {
							ia = oA + (i * sa1) + (i * sa2);
							ar = Av[ ia ];
							ai = Av[ ia + 1 ];
							tr = (tempR * ar) - (tempI * ai);
							ti = (tempR * ai) + (tempI * ar);
							tempR = tr;
							tempI = ti;
						}
						for ( k = i + 1; k < M; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = Av[ ia + 1 ];
							tempR += (ar * Bv[ kb ]) - (ai * Bv[ kb + 1 ]);
							tempI += (ar * Bv[ kb + 1 ]) + (ai * Bv[ kb ]);
						}
					} else {
						if ( nounit ) {
							ia = oA + (i * sa1) + (i * sa2);
							ar = Av[ ia ];
							ai = -Av[ ia + 1 ];
							tr = (tempR * ar) - (tempI * ai);
							ti = (tempR * ai) + (tempI * ar);
							tempR = tr;
							tempI = ti;
						}
						for ( k = i + 1; k < M; k++ ) {
							ia = oA + (k * sa1) + (i * sa2);
							kb = oB + (k * sb1) + (j * sb2);
							ar = Av[ ia ];
							ai = -Av[ ia + 1 ];
							tempR += (ar * Bv[ kb ]) - (ai * Bv[ kb + 1 ]);
							tempI += (ar * Bv[ kb + 1 ]) + (ai * Bv[ kb ]);
						}
					}
					Bv[ ib ] = (alphaR * tempR) - (alphaI * tempI);
					Bv[ ib + 1 ] = (alphaR * tempI) + (alphaI * tempR);
				}
			}
		}
	} else if ( transa === 'no-transpose' ) {
		if ( upper ) {
			for ( j = N - 1; j >= 0; j-- ) {
				tempR = alphaR;
				tempI = alphaI;
				if ( nounit ) {
					ia = oA + (j * sa1) + (j * sa2);
					ar = Av[ ia ];
					ai = Av[ ia + 1 ];
					tr = (tempR * ar) - (tempI * ai);
					ti = (tempR * ai) + (tempI * ar);
					tempR = tr;
					tempI = ti;
				}
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (j * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];
					Bv[ ib ] = (tempR * br) - (tempI * bi);
					Bv[ ib + 1 ] = (tempR * bi) + (tempI * br);
				}
				for ( k = 0; k < j; k++ ) {
					ia = oA + (k * sa1) + (j * sa2);
					ar = Av[ ia ];
					ai = Av[ ia + 1 ];
					if ( ar !== 0.0 || ai !== 0.0 ) {
						tr = (alphaR * ar) - (alphaI * ai);
						ti = (alphaR * ai) + (alphaI * ar);
						for ( i = 0; i < M; i++ ) {
							ib = oB + (i * sb1) + (j * sb2);
							kb = oB + (i * sb1) + (k * sb2);
							Bv[ ib ] += (tr * Bv[ kb ]) - (ti * Bv[ kb + 1 ]);
							Bv[ ib + 1 ] += (tr * Bv[ kb + 1 ]) + (ti * Bv[ kb ]);
						}
					}
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				tempR = alphaR;
				tempI = alphaI;
				if ( nounit ) {
					ia = oA + (j * sa1) + (j * sa2);
					ar = Av[ ia ];
					ai = Av[ ia + 1 ];
					tr = (tempR * ar) - (tempI * ai);
					ti = (tempR * ai) + (tempI * ar);
					tempR = tr;
					tempI = ti;
				}
				for ( i = 0; i < M; i++ ) {
					ib = oB + (i * sb1) + (j * sb2);
					br = Bv[ ib ];
					bi = Bv[ ib + 1 ];
					Bv[ ib ] = (tempR * br) - (tempI * bi);
					Bv[ ib + 1 ] = (tempR * bi) + (tempI * br);
				}
				for ( k = j + 1; k < N; k++ ) {
					ia = oA + (k * sa1) + (j * sa2);
					ar = Av[ ia ];
					ai = Av[ ia + 1 ];
					if ( ar !== 0.0 || ai !== 0.0 ) {
						tr = (alphaR * ar) - (alphaI * ai);
						ti = (alphaR * ai) + (alphaI * ar);
						for ( i = 0; i < M; i++ ) {
							ib = oB + (i * sb1) + (j * sb2);
							kb = oB + (i * sb1) + (k * sb2);
							Bv[ ib ] += (tr * Bv[ kb ]) - (ti * Bv[ kb + 1 ]);
							Bv[ ib + 1 ] += (tr * Bv[ kb + 1 ]) + (ti * Bv[ kb ]);
						}
					}
				}
			}
		}
	} else if ( upper ) {
		for ( k = 0; k < N; k++ ) {
			for ( j = 0; j < k; j++ ) {
				ia = oA + (j * sa1) + (k * sa2);
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				if ( ar !== 0.0 || ai !== 0.0 ) {
					if ( !noconj ) {
						ai = -ai;
					}
					tr = (alphaR * ar) - (alphaI * ai);
					ti = (alphaR * ai) + (alphaI * ar);
					for ( i = 0; i < M; i++ ) {
						jb = oB + (i * sb1) + (j * sb2);
						kb = oB + (i * sb1) + (k * sb2);
						Bv[ jb ] += (tr * Bv[ kb ]) - (ti * Bv[ kb + 1 ]);
						Bv[ jb + 1 ] += (tr * Bv[ kb + 1 ]) + (ti * Bv[ kb ]);
					}
				}
			}
			tempR = alphaR;
			tempI = alphaI;
			if ( nounit ) {
				ia = oA + (k * sa1) + (k * sa2);
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				if ( !noconj ) {
					ai = -ai;
				}
				tr = (tempR * ar) - (tempI * ai);
				ti = (tempR * ai) + (tempI * ar);
				tempR = tr;
				tempI = ti;
			}
			if ( tempR !== 1.0 || tempI !== 0.0 ) {
				for ( i = 0; i < M; i++ ) {
					kb = oB + (i * sb1) + (k * sb2);
					br = Bv[ kb ];
					bi = Bv[ kb + 1 ];
					Bv[ kb ] = (tempR * br) - (tempI * bi);
					Bv[ kb + 1 ] = (tempR * bi) + (tempI * br);
				}
			}
		}
	} else {
		for ( k = N - 1; k >= 0; k-- ) {
			for ( j = k + 1; j < N; j++ ) {
				ia = oA + (j * sa1) + (k * sa2);
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				if ( ar !== 0.0 || ai !== 0.0 ) {
					if ( !noconj ) {
						ai = -ai;
					}
					tr = (alphaR * ar) - (alphaI * ai);
					ti = (alphaR * ai) + (alphaI * ar);
					for ( i = 0; i < M; i++ ) {
						jb = oB + (i * sb1) + (j * sb2);
						kb = oB + (i * sb1) + (k * sb2);
						Bv[ jb ] += (tr * Bv[ kb ]) - (ti * Bv[ kb + 1 ]);
						Bv[ jb + 1 ] += (tr * Bv[ kb + 1 ]) + (ti * Bv[ kb ]);
					}
				}
			}
			tempR = alphaR;
			tempI = alphaI;
			if ( nounit ) {
				ia = oA + (k * sa1) + (k * sa2);
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				if ( !noconj ) {
					ai = -ai;
				}
				tr = (tempR * ar) - (tempI * ai);
				ti = (tempR * ai) + (tempI * ar);
				tempR = tr;
				tempI = ti;
			}
			if ( tempR !== 1.0 || tempI !== 0.0 ) {
				for ( i = 0; i < M; i++ ) {
					kb = oB + (i * sb1) + (k * sb2);
					br = Bv[ kb ];
					bi = Bv[ kb + 1 ];
					Bv[ kb ] = (tempR * br) - (tempI * bi);
					Bv[ kb + 1 ] = (tempR * bi) + (tempI * br);
				}
			}
		}
	}
}

/**
* Scans the strict upper triangle of a complex triangular matrix, and its diagonal when `nounit`.
*
* ## Notes
*
* -   `T[i,k]`, `k > i`, is the complex entry at `Av[oa + i*ea1 + k*ea2]` (real part; imaginary part next), the strict
*     upper triangle of an `nr`-by-`nr` matrix (pass the strides swapped for a lower triangle).
* -   Returns `2` when the scanned part may hold an Inf or NaN part (sums of the parts along the contiguous direction;
*     a sum that overflows also answers `2`, which only costs the caller the reference order). With `zeros`, it also
*     sums `1/(|re|+|im|)` (infinite for (0,0)) and returns `1` when the strict triangle may hold a (0,0). Otherwise
*     returns `0`.
*
* @private
* @param {NonNegativeInteger} nr - order of the triangle
* @param {boolean} nounit - whether the diagonal is scanned
* @param {boolean} zeros - whether to look for zeros in the strict triangle
* @param {Float64Array} Av - matrix (interleaved real and imaginary parts)
* @param {integer} ea1 - row stride of the triangle (in doubles)
* @param {integer} ea2 - column stride of the triangle (in doubles)
* @param {NonNegativeInteger} oa - index of the (0,0) entry (in doubles)
* @returns {integer} `2`, `1` or `0`
*/
function scanTriangle( nr, nounit, zeros, Av, ea1, ea2, oa ) {
	let s0 = 0.0;
	let s1 = 0.0;
	let r0 = 0.0;
	let ar;
	let ai;
	let n0;
	let pa;
	let st;
	let i;
	let k;
	if ( nounit ) {
		pa = oa;
		for ( i = 0; i < nr; i++ ) {
			s0 += Av[ pa ];
			s1 += Av[ pa + 1 ];
			pa += ea1 + ea2;
		}
	}
	const bycol = ( Math.abs( ea1 ) <= Math.abs( ea2 ) );
	st = ( bycol ) ? ea1 : ea2;
	for ( k = 0; k < nr; k++ ) {
		// Column k holds rows [0, k) along ea1; row k holds columns (k, nr) along ea2:
		if ( bycol ) {
			pa = oa + ( k * ea2 );
			n0 = k;
		} else {
			pa = oa + ( k * ea1 ) + ( ( k + 1 ) * ea2 );
			n0 = nr - k - 1;
		}
		if ( zeros ) {
			for ( i = 0; i < n0; i++ ) {
				ar = Av[ pa ];
				ai = Av[ pa + 1 ];
				s0 += ar;
				s1 += ai;
				r0 += 1.0 / ( Math.abs( ar ) + Math.abs( ai ) );
				pa += st;
			}
		} else {
			for ( i = 0; i < n0; i++ ) {
				s0 += Av[ pa ];
				s1 += Av[ pa + 1 ];
				pa += st;
			}
		}
	}
	s0 += s1;
	if ( s0 - s0 !== 0.0 ) {
		return 2;
	}
	return ( r0 - r0 === 0.0 ) ? 0 : 1;
}

/**
* Returns whether a complex matrix may hold an Inf or NaN part.
*
* ## Notes
*
* -   Sums the parts along the contiguous direction with two independent accumulators: an Inf or NaN makes the sum
*     non-finite. A sum that overflows also answers `true`, which only costs the caller the reference order.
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
			s0 += Xv[ p ];
			s1 += Xv[ p + 1 ];
			p += s;
		}
	}
	s0 += s1;
	return ( s0 - s0 !== 0.0 );
}

/**
* Returns whether the reference's right-side transposed product skips scaling a column of B (`IF (TEMP.NE.ONE)`
* with `TEMP = ALPHA*op(A(K,K))`): `(1,0)*(Inf,0)` is `(Inf,NaN)`, so the skip shows on a non-finite B.
*
* @private
* @param {NonNegativeInteger} N - order of A
* @param {boolean} nounit - whether the diagonal is read
* @param {number} alphaR - real part of alpha
* @param {number} alphaI - imaginary part of alpha
* @param {number} cs - `-1` to conjugate the diagonal, else `1`
* @param {Float64Array} Av - matrix (interleaved real and imaginary parts)
* @param {integer} sd - stride between diagonal entries (in doubles)
* @param {NonNegativeInteger} oa - index of A(0,0) (in doubles)
* @returns {boolean} boolean
*/
function skipsScaling( N, nounit, alphaR, alphaI, cs, Av, sd, oa ) {
	let pa;
	let ar;
	let ai;
	let k;
	if ( !nounit ) {
		return ( alphaR === 1.0 && alphaI === 0.0 );
	}
	pa = oa;
	for ( k = 0; k < N; k++ ) {
		ar = Av[ pa ];
		ai = cs * Av[ pa + 1 ];
		if ( ( alphaR * ar ) - ( alphaI * ai ) === 1.0 && ( alphaR * ai ) + ( alphaI * ar ) === 0.0 ) {
			return true;
		}
		pa += sd;
	}
	return false;
}


// MAIN //

/**
* Perform one of the matrix-matrix operations.
* B := alpha*op(A)*B,  or  B := alpha*B*op(A)
*
* where alpha is a complex scalar, B is an M-by-N matrix, A is a unit or
* non-unit, upper or lower triangular matrix, and op(A) is one of op(A) = A,
* op(A) = A^T, or op(A) = A^H.
*
* ## Notes
*
* -   2x2 *complex* register-tiled kernel (8 accumulator doubles, within V8's
*     ~16-f64 spill budget; a 4x4 complex tile is 32 doubles, over budget).
*     All `side`/`transa` cases fold into a single pair of directional kernels
*     via effective strides (dtrmm precedent): `B := alpha*B*op(A)` is
*     `B^T := alpha*op(A)^T*B^T` — a left-side problem with B's and A's strides
*     swapped and `uplo` flipped; `transa` in {transpose, conjugate-transpose}
*     swaps A's strides and flips `uplo` again. Conjugation (op=A^H) is folded
*     into a hoisted sign (`conjSign`) applied to every imaginary A value at
*     load, never a per-element branch.
* -   The effective-upper kernel walks 2-row tiles top-down, the
*     effective-lower kernel bottom-up, so every row a tile reads is either not
*     yet overwritten or cached from the tile's own 2x2 diagonal corner of B
*     (held in registers before the tile is written) — preserving the
*     reference's in-place traversal semantics.
* -   The reference's `!== 0.0` skip-guards inside the loops are dropped (dgemm
*     precedent); the alpha == 0 quick path is preserved.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {TransposeOperation} transa - `'no-transpose'`, `'transpose'`, or `'conjugate-transpose'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {Complex128} alpha - complex scalar
* @param {Complex128Array} A - complex triangular matrix
* @param {integer} strideA1 - stride of first dim of A (complex elements)
* @param {integer} strideA2 - stride of second dim of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Complex128Array} B - complex matrix, modified in-place
* @param {integer} strideB1 - stride of first dim of B (complex elements)
* @param {integer} strideB2 - stride of second dim of B (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (in complex elements)
* @returns {Complex128Array} `B`
*/
function ztrmm( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ) {
	// 2x2 complex accumulators (8 doubles):
	let c00r, c00i, c01r, c01i, c10r, c10i, c11r, c11i;

	// Cached 2x2 diagonal corner of B (read before the tile is overwritten):
	let b00r, b00i, b01r, b01i, b10r, b10i, b11r, b11i;

	// Triangular 2x2 corner of A and diagonal:
	let t01r, t01i, d0r, d0i, d1r, d1i, a0r, a0i, a1r, a1i, e0r, e0i, e1r, e1i;
	let eup, ea1, ea2, eb1, eb2, nr, nc, pd, pdd, pa, pa0, pa1, pb, pb0, pb1;
	let pw, ar, ai, br, bi, er, ei, tr, ti, i0, i, j, l;

	if ( M === 0 || N === 0 ) {
		return B;
	}

	const alphaR = real( alpha );
	const alphaI = imag( alpha );

	const Av = reinterpret( A, 0 );
	const oA = offsetA * 2;
	const Bv = reinterpret( B, 0 );
	const oB = offsetB * 2;

	// When alpha is zero, set B to zero:
	if ( alphaR === 0.0 && alphaI === 0.0 ) {
		for ( j = 0; j < N; j++ ) {
			pb = oB + ( j * strideB2 * 2 );
			for ( i = 0; i < M; i++ ) {
				Bv[ pb ] = 0.0;
				Bv[ pb + 1 ] = 0.0;
				pb += strideB1 * 2;
			}
		}
		return B;
	}

	const nounit = ( diag === 'non-unit' );
	eup = ( uplo === 'upper' );
	const conjSign = ( transa === 'conjugate-transpose' ) ? -1.0 : 1.0;

	// Fold `side` and `transa` into effective (doubled) strides so a single
	// pair of directional kernels covers all cases. Right side: B :=
	// alpha*B*op(A) is B^T := alpha*op(A)^T*B^T — a left-side problem on the
	// transposed (stride-swapped) operands with `uplo` flipped.
	if ( side === 'left' ) {
		nr = M;
		nc = N;
		ea1 = strideA1 * 2;
		ea2 = strideA2 * 2;
		eb1 = strideB1 * 2;
		eb2 = strideB2 * 2;
	} else {
		nr = N;
		nc = M;
		ea1 = strideA2 * 2;
		ea2 = strideA1 * 2;
		eb1 = strideB2 * 2;
		eb2 = strideB1 * 2;
		eup = !eup;
	}
	// Transposing A (transpose or conjugate-transpose) swaps its strides and
	// flips the stored triangle:
	if ( transa !== 'no-transpose' ) {
		tr = ea1;
		ea1 = ea2;
		ea2 = tr;
		eup = !eup;
	}

	// Zero skips (ticket 0156): the reference skips an update whose multiplier
	// is (0,0) (`IF (B(K,J).NE.ZERO)` on the left with no transpose, with the
	// product by the diagonal inside the skip; `IF (A(K,J).NE.ZERO)` on the
	// right), and on the right with a transpose the scaling of a column of B
	// by `TEMP = ALPHA*op(A(K,K))` when it is (1,0). The tiled path below
	// multiplies anyway, which changes the result only when the other factor
	// has an Inf or NaN part (0*Inf = NaN, (1,0)*(Inf,0) = (Inf,NaN)). Such
	// calls run the reference order instead: a non-finite alpha, an Inf or
	// NaN in the part of A that is read, or on the right an Inf or NaN in B
	// next to a (0,0) in A's strict triangle or a skipped scaling.
	if ( eup ) {
		l = scanTriangle( nr, nounit, side !== 'left', Av, ea1, ea2, oA );
	} else {
		l = scanTriangle( nr, nounit, side !== 'left', Av, ea2, ea1, oA );
	}
	if ( l !== 2 && side !== 'left' && ( l === 1 || ( transa !== 'no-transpose' && skipsScaling( N, nounit, alphaR, alphaI, conjSign, Av, ( strideA1 + strideA2 ) * 2, oA ) ) ) ) { // eslint-disable-line max-len
		l = ( hasNonFinite( M, N, Bv, strideB1 * 2, strideB2 * 2, oB ) ) ? 2 : 0;
	}
	if ( alphaR - alphaR !== 0.0 || alphaI - alphaI !== 0.0 || l === 2 ) {
		referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
		return B;
	}

	const mb = nr - ( nr % 2 );
	const nb2 = nc - ( nc % 2 );

	if ( eup ) {
		// Upper: top-down 2-row tiles.
		for ( i0 = 0; i0 < mb; i0 += 2 ) {
			pd = oA + ( i0 * ea1 ) + ( i0 * ea2 );
			t01r = Av[ pd + ea2 ];
			t01i = conjSign * Av[ pd + ea2 + 1 ];
			if ( nounit ) {
				d0r = Av[ pd ];
				d0i = conjSign * Av[ pd + 1 ];
				d1r = Av[ pd + ea1 + ea2 ];
				d1i = conjSign * Av[ pd + ea1 + ea2 + 1 ];
			} else {
				d0r = 1.0;
				d0i = 0.0;
				d1r = 1.0;
				d1i = 0.0;
			}
			for ( j = 0; j < nb2; j += 2 ) {
				pb = oB + ( i0 * eb1 ) + ( j * eb2 );
				pw = pb;
				b00r = Bv[ pw ]; b00i = Bv[ pw + 1 ];
				b10r = Bv[ pw + eb1 ]; b10i = Bv[ pw + eb1 + 1 ];
				pw += eb2;
				b01r = Bv[ pw ]; b01i = Bv[ pw + 1 ];
				b11r = Bv[ pw + eb1 ]; b11i = Bv[ pw + eb1 + 1 ];

				c00r = 0.0; c00i = 0.0; c01r = 0.0; c01i = 0.0;
				c10r = 0.0; c10i = 0.0; c11r = 0.0; c11i = 0.0;

				// Uniform part: rows l >= i0+2 are not yet overwritten.
				pa0 = pd + ( 2 * ea2 );
				pa1 = pa0 + ea1;
				pb0 = oB + ( ( i0 + 2 ) * eb1 ) + ( j * eb2 );
				pb1 = pb0 + eb2;
				for ( l = i0 + 2; l < nr; l++ ) {
					a0r = Av[ pa0 ]; a0i = conjSign * Av[ pa0 + 1 ];
					a1r = Av[ pa1 ]; a1i = conjSign * Av[ pa1 + 1 ];
					e0r = Bv[ pb0 ]; e0i = Bv[ pb0 + 1 ];
					e1r = Bv[ pb1 ]; e1i = Bv[ pb1 + 1 ];
					c00r += ( a0r * e0r ) - ( a0i * e0i ); c00i += ( a0r * e0i ) + ( a0i * e0r );
					c01r += ( a0r * e1r ) - ( a0i * e1i ); c01i += ( a0r * e1i ) + ( a0i * e1r );
					c10r += ( a1r * e0r ) - ( a1i * e0i ); c10i += ( a1r * e0i ) + ( a1i * e0r );
					c11r += ( a1r * e1r ) - ( a1i * e1i ); c11i += ( a1r * e1i ) + ( a1i * e1r );
					pa0 += ea2; pa1 += ea2;
					pb0 += eb1; pb1 += eb1;
				}

				// Triangular corner (cached B; `diag` honored via d*):
				c00r += ( d0r * b00r ) - ( d0i * b00i ) + ( t01r * b10r ) - ( t01i * b10i );
				c00i += ( d0r * b00i ) + ( d0i * b00r ) + ( t01r * b10i ) + ( t01i * b10r );
				c01r += ( d0r * b01r ) - ( d0i * b01i ) + ( t01r * b11r ) - ( t01i * b11i );
				c01i += ( d0r * b01i ) + ( d0i * b01r ) + ( t01r * b11i ) + ( t01i * b11r );
				c10r += ( d1r * b10r ) - ( d1i * b10i );
				c10i += ( d1r * b10i ) + ( d1i * b10r );
				c11r += ( d1r * b11r ) - ( d1i * b11i );
				c11i += ( d1r * b11i ) + ( d1i * b11r );

				pw = pb;
				Bv[ pw ] = ( alphaR * c00r ) - ( alphaI * c00i ); Bv[ pw + 1 ] = ( alphaR * c00i ) + ( alphaI * c00r );
				Bv[ pw + eb1 ] = ( alphaR * c10r ) - ( alphaI * c10i ); Bv[ pw + eb1 + 1 ] = ( alphaR * c10i ) + ( alphaI * c10r );
				pw += eb2;
				Bv[ pw ] = ( alphaR * c01r ) - ( alphaI * c01i ); Bv[ pw + 1 ] = ( alphaR * c01i ) + ( alphaI * c01r );
				Bv[ pw + eb1 ] = ( alphaR * c11r ) - ( alphaI * c11i ); Bv[ pw + eb1 + 1 ] = ( alphaR * c11i ) + ( alphaI * c11r );
			}
			// Edge columns [nb2, nc): 2x1 kernel.
			for ( j = nb2; j < nc; j++ ) {
				pb = oB + ( i0 * eb1 ) + ( j * eb2 );
				b00r = Bv[ pb ]; b00i = Bv[ pb + 1 ];
				b10r = Bv[ pb + eb1 ]; b10i = Bv[ pb + eb1 + 1 ];
				c00r = 0.0; c00i = 0.0; c10r = 0.0; c10i = 0.0;
				pa0 = pd + ( 2 * ea2 );
				pa1 = pa0 + ea1;
				pb0 = oB + ( ( i0 + 2 ) * eb1 ) + ( j * eb2 );
				for ( l = i0 + 2; l < nr; l++ ) {
					a0r = Av[ pa0 ]; a0i = conjSign * Av[ pa0 + 1 ];
					a1r = Av[ pa1 ]; a1i = conjSign * Av[ pa1 + 1 ];
					e0r = Bv[ pb0 ]; e0i = Bv[ pb0 + 1 ];
					c00r += ( a0r * e0r ) - ( a0i * e0i ); c00i += ( a0r * e0i ) + ( a0i * e0r );
					c10r += ( a1r * e0r ) - ( a1i * e0i ); c10i += ( a1r * e0i ) + ( a1i * e0r );
					pa0 += ea2; pa1 += ea2;
					pb0 += eb1;
				}
				c00r += ( d0r * b00r ) - ( d0i * b00i ) + ( t01r * b10r ) - ( t01i * b10i );
				c00i += ( d0r * b00i ) + ( d0i * b00r ) + ( t01r * b10i ) + ( t01i * b10r );
				c10r += ( d1r * b10r ) - ( d1i * b10i );
				c10i += ( d1r * b10i ) + ( d1i * b10r );
				Bv[ pb ] = ( alphaR * c00r ) - ( alphaI * c00i ); Bv[ pb + 1 ] = ( alphaR * c00i ) + ( alphaI * c00r );
				Bv[ pb + eb1 ] = ( alphaR * c10r ) - ( alphaI * c10i ); Bv[ pb + eb1 + 1 ] = ( alphaR * c10i ) + ( alphaI * c10r );
			}
		}
		// Remainder row [mb, nr) (at most one), processed after the tiles.
		for ( i = mb; i < nr; i++ ) {
			for ( j = 0; j < nc; j++ ) {
				pb = oB + ( i * eb1 ) + ( j * eb2 );
				br = Bv[ pb ]; bi = Bv[ pb + 1 ];
				if ( nounit ) {
					pdd = oA + ( i * ( ea1 + ea2 ) );
					ar = Av[ pdd ]; ai = conjSign * Av[ pdd + 1 ];
					tr = ( ar * br ) - ( ai * bi );
					ti = ( ar * bi ) + ( ai * br );
				} else {
					tr = br;
					ti = bi;
				}
				pa = oA + ( i * ea1 ) + ( ( i + 1 ) * ea2 );
				pb0 = pb + eb1;
				for ( l = i + 1; l < nr; l++ ) {
					ar = Av[ pa ]; ai = conjSign * Av[ pa + 1 ];
					er = Bv[ pb0 ]; ei = Bv[ pb0 + 1 ];
					tr += ( ar * er ) - ( ai * ei );
					ti += ( ar * ei ) + ( ai * er );
					pa += ea2;
					pb0 += eb1;
				}
				Bv[ pb ] = ( alphaR * tr ) - ( alphaI * ti );
				Bv[ pb + 1 ] = ( alphaR * ti ) + ( alphaI * tr );
			}
		}
	} else {
		// Lower: bottom-up. Remainder row [mb, nr) goes first (descending);
		// it reads only rows above itself, which are still old.
		for ( i = nr - 1; i >= mb; i-- ) {
			for ( j = 0; j < nc; j++ ) {
				pb = oB + ( i * eb1 ) + ( j * eb2 );
				br = Bv[ pb ]; bi = Bv[ pb + 1 ];
				if ( nounit ) {
					pdd = oA + ( i * ( ea1 + ea2 ) );
					ar = Av[ pdd ]; ai = conjSign * Av[ pdd + 1 ];
					tr = ( ar * br ) - ( ai * bi );
					ti = ( ar * bi ) + ( ai * br );
				} else {
					tr = br;
					ti = bi;
				}
				pa = oA + ( i * ea1 );
				pb0 = oB + ( j * eb2 );
				for ( l = 0; l < i; l++ ) {
					ar = Av[ pa ]; ai = conjSign * Av[ pa + 1 ];
					er = Bv[ pb0 ]; ei = Bv[ pb0 + 1 ];
					tr += ( ar * er ) - ( ai * ei );
					ti += ( ar * ei ) + ( ai * er );
					pa += ea2;
					pb0 += eb1;
				}
				Bv[ pb ] = ( alphaR * tr ) - ( alphaI * ti );
				Bv[ pb + 1 ] = ( alphaR * ti ) + ( alphaI * tr );
			}
		}
		for ( i0 = mb - 2; i0 >= 0; i0 -= 2 ) {
			pd = oA + ( i0 * ea1 ) + ( i0 * ea2 );
			// Mirrored corner: t01 = T(i0+1, i0).
			t01r = Av[ pd + ea1 ];
			t01i = conjSign * Av[ pd + ea1 + 1 ];
			if ( nounit ) {
				d0r = Av[ pd ];
				d0i = conjSign * Av[ pd + 1 ];
				d1r = Av[ pd + ea1 + ea2 ];
				d1i = conjSign * Av[ pd + ea1 + ea2 + 1 ];
			} else {
				d0r = 1.0;
				d0i = 0.0;
				d1r = 1.0;
				d1i = 0.0;
			}
			for ( j = 0; j < nb2; j += 2 ) {
				pb = oB + ( i0 * eb1 ) + ( j * eb2 );
				pw = pb;
				b00r = Bv[ pw ]; b00i = Bv[ pw + 1 ];
				b10r = Bv[ pw + eb1 ]; b10i = Bv[ pw + eb1 + 1 ];
				pw += eb2;
				b01r = Bv[ pw ]; b01i = Bv[ pw + 1 ];
				b11r = Bv[ pw + eb1 ]; b11i = Bv[ pw + eb1 + 1 ];

				c00r = 0.0; c00i = 0.0; c01r = 0.0; c01i = 0.0;
				c10r = 0.0; c10i = 0.0; c11r = 0.0; c11i = 0.0;

				// Uniform part: rows l < i0 are not yet overwritten.
				pa0 = oA + ( i0 * ea1 );
				pa1 = pa0 + ea1;
				pb0 = oB + ( j * eb2 );
				pb1 = pb0 + eb2;
				for ( l = 0; l < i0; l++ ) {
					a0r = Av[ pa0 ]; a0i = conjSign * Av[ pa0 + 1 ];
					a1r = Av[ pa1 ]; a1i = conjSign * Av[ pa1 + 1 ];
					e0r = Bv[ pb0 ]; e0i = Bv[ pb0 + 1 ];
					e1r = Bv[ pb1 ]; e1i = Bv[ pb1 + 1 ];
					c00r += ( a0r * e0r ) - ( a0i * e0i ); c00i += ( a0r * e0i ) + ( a0i * e0r );
					c01r += ( a0r * e1r ) - ( a0i * e1i ); c01i += ( a0r * e1i ) + ( a0i * e1r );
					c10r += ( a1r * e0r ) - ( a1i * e0i ); c10i += ( a1r * e0i ) + ( a1i * e0r );
					c11r += ( a1r * e1r ) - ( a1i * e1i ); c11i += ( a1r * e1i ) + ( a1i * e1r );
					pa0 += ea2; pa1 += ea2;
					pb0 += eb1; pb1 += eb1;
				}

				// Triangular corner (mirrored):
				c00r += ( d0r * b00r ) - ( d0i * b00i );
				c00i += ( d0r * b00i ) + ( d0i * b00r );
				c01r += ( d0r * b01r ) - ( d0i * b01i );
				c01i += ( d0r * b01i ) + ( d0i * b01r );
				c10r += ( t01r * b00r ) - ( t01i * b00i ) + ( d1r * b10r ) - ( d1i * b10i );
				c10i += ( t01r * b00i ) + ( t01i * b00r ) + ( d1r * b10i ) + ( d1i * b10r );
				c11r += ( t01r * b01r ) - ( t01i * b01i ) + ( d1r * b11r ) - ( d1i * b11i );
				c11i += ( t01r * b01i ) + ( t01i * b01r ) + ( d1r * b11i ) + ( d1i * b11r );

				pw = pb;
				Bv[ pw ] = ( alphaR * c00r ) - ( alphaI * c00i ); Bv[ pw + 1 ] = ( alphaR * c00i ) + ( alphaI * c00r );
				Bv[ pw + eb1 ] = ( alphaR * c10r ) - ( alphaI * c10i ); Bv[ pw + eb1 + 1 ] = ( alphaR * c10i ) + ( alphaI * c10r );
				pw += eb2;
				Bv[ pw ] = ( alphaR * c01r ) - ( alphaI * c01i ); Bv[ pw + 1 ] = ( alphaR * c01i ) + ( alphaI * c01r );
				Bv[ pw + eb1 ] = ( alphaR * c11r ) - ( alphaI * c11i ); Bv[ pw + eb1 + 1 ] = ( alphaR * c11i ) + ( alphaI * c11r );
			}
			// Edge columns [nb2, nc): 2x1 kernel.
			for ( j = nb2; j < nc; j++ ) {
				pb = oB + ( i0 * eb1 ) + ( j * eb2 );
				b00r = Bv[ pb ]; b00i = Bv[ pb + 1 ];
				b10r = Bv[ pb + eb1 ]; b10i = Bv[ pb + eb1 + 1 ];
				c00r = 0.0; c00i = 0.0; c10r = 0.0; c10i = 0.0;
				pa0 = oA + ( i0 * ea1 );
				pa1 = pa0 + ea1;
				pb0 = oB + ( j * eb2 );
				for ( l = 0; l < i0; l++ ) {
					a0r = Av[ pa0 ]; a0i = conjSign * Av[ pa0 + 1 ];
					a1r = Av[ pa1 ]; a1i = conjSign * Av[ pa1 + 1 ];
					e0r = Bv[ pb0 ]; e0i = Bv[ pb0 + 1 ];
					c00r += ( a0r * e0r ) - ( a0i * e0i ); c00i += ( a0r * e0i ) + ( a0i * e0r );
					c10r += ( a1r * e0r ) - ( a1i * e0i ); c10i += ( a1r * e0i ) + ( a1i * e0r );
					pa0 += ea2; pa1 += ea2;
					pb0 += eb1;
				}
				c00r += ( d0r * b00r ) - ( d0i * b00i );
				c00i += ( d0r * b00i ) + ( d0i * b00r );
				c10r += ( t01r * b00r ) - ( t01i * b00i ) + ( d1r * b10r ) - ( d1i * b10i );
				c10i += ( t01r * b00i ) + ( t01i * b00r ) + ( d1r * b10i ) + ( d1i * b10r );
				Bv[ pb ] = ( alphaR * c00r ) - ( alphaI * c00i ); Bv[ pb + 1 ] = ( alphaR * c00i ) + ( alphaI * c00r );
				Bv[ pb + eb1 ] = ( alphaR * c10r ) - ( alphaI * c10i ); Bv[ pb + eb1 + 1 ] = ( alphaR * c10i ) + ( alphaI * c10r );
			}
		}
	}
	return B;
}


// EXPORTS //

export default ztrmm;
