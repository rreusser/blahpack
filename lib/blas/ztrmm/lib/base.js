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


// VARIABLES //

// Terms per strip of packed `alpha*op(A)` factors on the right (two rows of a tile), and columns per block when a
// tile row spans several strips. Fixed sizes, not workspace (CONVENTIONS D4):
const KC = 256;
const JC = 64;

const PACK = new Float64Array( 4 * KC );
const PART = new Float64Array( 4 * JC );

// One element recomputed with the reference's skips (`exactElem`):
const EX = new Float64Array( 2 );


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
* Scans the strict upper triangle of a complex triangular matrix, with its diagonal when `nounit`.
*
* ## Notes
*
* -   `T[i,k]`, `k > i`, is the complex entry at `Av[oa + i*ea1 + k*ea2]` (real part; imaginary part next), the strict
*     upper triangle of an `nr`-by-`nr` matrix (pass the strides swapped for a lower triangle).
* -   Returns `2` when the scanned part may hold an Inf or NaN part (sums of the parts along the contiguous direction;
*     a sum that overflows also answers `2`, which only costs the caller the reference order). With `zeros`, it also
*     sums `1/(|re|+|im|)` (infinite for (0,0)) and returns `1` when the scanned part may hold a (0,0) (one on the
*     diagonal only costs the caller a scan of `B`). Otherwise returns `0`.
*
* @private
* @param {NonNegativeInteger} nr - order of the triangle
* @param {boolean} nounit - whether the diagonal is scanned
* @param {boolean} zeros - whether to look for zeros
* @param {Float64Array} Av - matrix (interleaved real and imaginary parts)
* @param {integer} ea1 - row stride of the triangle (in doubles)
* @param {integer} ea2 - column stride of the triangle (in doubles)
* @param {NonNegativeInteger} oa - index of the (0,0) entry (in doubles)
* @returns {integer} `2`, `1` or `0`
*/
function scanTriangle( nr, nounit, zeros, Av, ea1, ea2, oa ) {
	const d = ( nounit ) ? 1 : 0;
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
	const bycol = ( Math.abs( ea1 ) <= Math.abs( ea2 ) );
	st = ( bycol ) ? ea1 : ea2;
	for ( k = 0; k < nr; k++ ) {
		// Column k holds rows [0, k) along ea1, row k columns (k, nr) along ea2, each with the diagonal when nounit:
		if ( bycol ) {
			pa = oa + ( k * ea2 );
			n0 = k + d;
		} else {
			pa = oa + ( k * ea1 ) + ( ( k + 1 - d ) * ea2 );
			n0 = nr - k - 1 + d;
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
* -   Sums `0*x` over the parts along the contiguous direction with two independent accumulators: a signed zero for
*     a finite part, NaN for an Inf or NaN part. The answer does not depend on the order of the sum.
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
			s0 += Xv[ p ] * 0.0;
			s1 += Xv[ p + 1 ] * 0.0;
			p += s;
		}
	}
	return ( s0 + s1 !== 0.0 );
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

/**
* Finishes one column of B on the left with no transpose in the reference's order, with its skip, when the scaling of
* B by `alpha` met a product that underflowed to (0,0).
*
* ## Notes
*
* -   Rows before `i0` hold `TEMP = ALPHA*B(K,J)` already (a (0,0) there is an original zero, which the reference
*     skips); rows from `i0` on are as given. The step for row `K` reads `B(K,J)` before any other step writes it, and
*     each element gets the same operations as in the reference (only elements in different rows are reordered).
*
* @private
* @param {boolean} upper - whether A is upper triangular
* @param {boolean} nounit - whether the diagonal is read
* @param {PositiveInteger} M - number of rows
* @param {NonNegativeInteger} i0 - first row not yet scaled
* @param {number} alphaR - real part of `alpha`
* @param {number} alphaI - imaginary part of `alpha`
* @param {Float64Array} Av - triangular matrix (interleaved)
* @param {integer} sa1 - row stride of A (in doubles)
* @param {integer} sa2 - column stride of A (in doubles)
* @param {NonNegativeInteger} oA - index of A(0,0) (in doubles)
* @param {Float64Array} Bv - matrix (interleaved)
* @param {integer} sb1 - row stride of B (in doubles)
* @param {NonNegativeInteger} ob - index of the column's first entry (in doubles)
*/
function leftColumn( upper, nounit, M, i0, alphaR, alphaI, Av, sa1, sa2, oA, Bv, sb1, ob ) {
	let tempR;
	let tempI;
	let ia;
	let ib;
	let kb;
	let ar;
	let ai;
	let br;
	let bi;
	let s;
	let i;
	let k;
	for ( s = 0; s < M; s++ ) {
		k = ( upper ) ? s : M - 1 - s;
		kb = ob + ( k * sb1 );
		br = Bv[ kb ];
		bi = Bv[ kb + 1 ];
		if ( br === 0.0 && bi === 0.0 ) {
			continue;
		}
		if ( k < i0 ) {
			tempR = br;
			tempI = bi;
		} else {
			tempR = ( alphaR * br ) - ( alphaI * bi );
			tempI = ( alphaR * bi ) + ( alphaI * br );
		}
		if ( nounit ) {
			ia = oA + ( k * ( sa1 + sa2 ) );
			ar = Av[ ia ];
			ai = Av[ ia + 1 ];
			Bv[ kb ] = ( tempR * ar ) - ( tempI * ai );
			Bv[ kb + 1 ] = ( tempR * ai ) + ( tempI * ar );
		} else {
			Bv[ kb ] = tempR;
			Bv[ kb + 1 ] = tempI;
		}
		if ( upper ) {
			for ( i = 0; i < k; i++ ) {
				ib = ob + ( i * sb1 );
				ia = oA + ( i * sa1 ) + ( k * sa2 );
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				Bv[ ib ] += ( tempR * ar ) - ( tempI * ai );
				Bv[ ib + 1 ] += ( tempR * ai ) + ( tempI * ar );
			}
		} else {
			for ( i = k + 1; i < M; i++ ) {
				ib = ob + ( i * sb1 );
				ia = oA + ( i * sa1 ) + ( k * sa2 );
				ar = Av[ ia ];
				ai = Av[ ia + 1 ];
				Bv[ ib ] += ( tempR * ar ) - ( tempI * ai );
				Bv[ ib + 1 ] += ( tempR * ai ) + ( tempI * ar );
			}
		}
	}
}


/**
* Computes one element of the effective left-side problem with the reference's skips, in its order.
*
* ## Notes
*
* -   The reference skips a term whose multiplier is (0,0): `B(K,J)` on the left with no transpose (with the product
*     by the diagonal: such an element keeps its zero), `A(K,J)` on the right; and on the right with a transpose the
*     scaling by `TEMP = ALPHA*op(A(K,K))` when it is (1,0). With finite data a skipped term would add a zero, which
*     can change only the sign of a zero part, so the tiled path recomputes a part that is zero here.
* -   On the left B is already scaled by `alpha`, except its (0,0) entries, which are left as they are.
* -   Writes the result to `EX`.
*
* @private
* @param {NonNegativeInteger} i - effective row
* @param {NonNegativeInteger} j - effective column
* @param {NonNegativeInteger} nr - order of the triangle
* @param {boolean} eup - whether the effective triangle is upper
* @param {boolean} desc - whether a lower row sums away from the diagonal
* @param {boolean} nounit - whether the diagonal is read
* @param {boolean} right - whether factors of A carry `alpha`
* @param {boolean} notrans - whether `transa` is `'no-transpose'`
* @param {number} alphaR - real part of `alpha`
* @param {number} alphaI - imaginary part of `alpha`
* @param {Float64Array} Av - triangular matrix (interleaved)
* @param {integer} ea1 - effective row stride of A (in doubles)
* @param {integer} ea2 - effective column stride of A (in doubles)
* @param {NonNegativeInteger} oA - index of A(0,0) (in doubles)
* @param {number} cs - `-1` to conjugate A, else `1`
* @param {Float64Array} Bv - matrix (interleaved), not yet overwritten in the rows the element reads
* @param {integer} eb1 - effective row stride of B (in doubles)
* @param {integer} eb2 - effective column stride of B (in doubles)
* @param {NonNegativeInteger} oB - index of B(0,0) (in doubles)
*/
function exactElem( i, j, nr, eup, desc, nounit, right, notrans, alphaR, alphaI, Av, ea1, ea2, oA, cs, Bv, eb1, eb2, oB ) {
	let pa;
	let pb;
	let ar;
	let ai;
	let br;
	let bi;
	let dr;
	let di;
	let tr;
	let ti;
	let sa;
	let sb;
	let l0;
	let l1;
	let l;

	pa = oA + ( i * ( ea1 + ea2 ) );
	pb = oB + ( i * eb1 ) + ( j * eb2 );
	br = Bv[ pb ];
	bi = Bv[ pb + 1 ];
	dr = alphaR;
	di = alphaI;
	if ( nounit ) {
		ar = Av[ pa ];
		ai = cs * Av[ pa + 1 ];
		dr = ar;
		di = ai;
		if ( right ) {
			dr = ( alphaR * ar ) - ( alphaI * ai );
			di = ( alphaR * ai ) + ( alphaI * ar );
		}
	}
	tr = br;
	ti = bi;
	if ( right ) {
		if ( notrans || dr !== 1.0 || di !== 0.0 ) {
			tr = ( dr * br ) - ( di * bi );
			ti = ( dr * bi ) + ( di * br );
		}
	} else if ( nounit && ( br !== 0.0 || bi !== 0.0 ) ) {
		tr = ( dr * br ) - ( di * bi );
		ti = ( dr * bi ) + ( di * br );
	}
	// Terms l0, l0+1, ... (or downward), l1 of them, ascending from the diagonal (upper), toward it, or away from it:
	l0 = 0;
	l1 = i;
	sa = ea2;
	sb = eb1;
	if ( eup ) {
		l0 = i + 1;
		l1 = nr - i - 1;
	} else if ( desc ) {
		l0 = i - 1;
		sa = -ea2;
		sb = -eb1;
	}
	pa = oA + ( i * ea1 ) + ( l0 * ea2 );
	pb = oB + ( l0 * eb1 ) + ( j * eb2 );
	for ( l = 0; l < l1; l++ ) {
		ar = Av[ pa ];
		ai = cs * Av[ pa + 1 ];
		br = Bv[ pb ];
		bi = Bv[ pb + 1 ];
		pa += sa;
		pb += sb;
		if ( right ) {
			if ( ar === 0.0 && ai === 0.0 ) {
				continue;
			}
			dr = ( alphaR * ar ) - ( alphaI * ai );
			ai = ( alphaR * ai ) + ( alphaI * ar );
			ar = dr;
		} else if ( br === 0.0 && bi === 0.0 ) {
			continue;
		}
		tr += ( ar * br ) - ( ai * bi );
		ti += ( ar * bi ) + ( ai * br );
	}
	EX[ 0 ] = tr;
	EX[ 1 ] = ti;
}

/**
* Computes one row of the effective left-side problem in the reference's order (the row left over by the 2-row tiles).
*
* ## Notes
*
* -   The row's sum starts at its diagonal term and adds one complex product per term: ascending from the diagonal in
*     an effective upper triangle, toward the diagonal (`desc` false) or away from it (`desc` true) in a lower one.
* -   On the right (`right`), each factor of A is `alpha*op(A)` as the reference forms it (`TEMP = ALPHA*A(K,J)`), and
*     a unit diagonal contributes `alpha*b`. On the left, B is already scaled by `alpha` when `transa` is
*     `'no-transpose'`, and otherwise the sum is scaled by `alpha` at the end (the reference's `B(I,J) = ALPHA*TEMP`).
*
* @private
* @param {NonNegativeInteger} i - row index
* @param {NonNegativeInteger} nr - order of the triangle
* @param {NonNegativeInteger} nc - number of columns
* @param {boolean} eup - whether the effective triangle is upper
* @param {boolean} desc - whether a lower row sums away from the diagonal
* @param {boolean} nounit - whether the diagonal is read
* @param {boolean} right - whether factors of A carry `alpha`
* @param {boolean} notrans - whether `transa` is `'no-transpose'` (else, on the left, the sum is scaled by `alpha` at
*     the end; on the right, a diagonal factor of (1,0) is skipped)
* @param {boolean} zs - whether a zero part is recomputed with the reference's skips (`exactElem`)
* @param {number} alphaR - real part of `alpha`
* @param {number} alphaI - imaginary part of `alpha`
* @param {Float64Array} Av - triangular matrix (interleaved)
* @param {integer} ea1 - effective row stride of A (in doubles)
* @param {integer} ea2 - effective column stride of A (in doubles)
* @param {NonNegativeInteger} oA - index of A(0,0) (in doubles)
* @param {number} cs - `-1` to conjugate A, else `1`
* @param {Float64Array} Bv - input/output matrix (interleaved)
* @param {integer} eb1 - effective row stride of B (in doubles)
* @param {integer} eb2 - effective column stride of B (in doubles)
* @param {NonNegativeInteger} oB - index of B(0,0) (in doubles)
*/
function singleRow( i, nr, nc, eup, desc, nounit, right, notrans, zs, alphaR, alphaI, Av, ea1, ea2, oA, cs, Bv, eb1, eb2, oB ) {
	let d0r;
	let d0i;
	let pa0;
	let pb0;
	let pl;
	let sa;
	let sb;
	let nl;
	let pa;
	let pb;
	let ar;
	let ai;
	let br;
	let bi;
	let er;
	let ei;
	let dm;
	let tr;
	let ti;
	let j;
	let l;

	pa = oA + ( i * ( ea1 + ea2 ) );
	d0r = 1.0;
	d0i = 0.0;
	if ( nounit ) {
		ar = Av[ pa ];
		ai = cs * Av[ pa + 1 ];
		if ( right ) {
			d0r = ( alphaR * ar ) - ( alphaI * ai );
			d0i = ( alphaR * ai ) + ( alphaI * ar );
		} else {
			d0r = ar;
			d0i = ai;
		}
	} else if ( right ) {
		d0r = alphaR;
		d0i = alphaI;
	}
	// The diagonal factor multiplies, except a unit diagonal on the left and (1,0) on the right with a transpose:
	dm = ( nounit || right ) && !( right && !notrans && d0r === 1.0 && d0i === 0.0 );

	// An effective upper remainder row is the last row: its sum is the diagonal term alone.
	nl = ( eup ) ? 0 : i;
	if ( desc ) {
		pa0 = pa - ea2;
		pb0 = oB + ( ( i - 1 ) * eb1 );
		sa = -ea2;
		sb = -eb1;
	} else {
		pa0 = oA + ( i * ea1 );
		pb0 = oB;
		sa = ea2;
		sb = eb1;
	}
	for ( j = 0; j < nc; j++ ) {
		pb = oB + ( i * eb1 ) + ( j * eb2 );
		br = Bv[ pb ];
		bi = Bv[ pb + 1 ];
		if ( dm ) {
			tr = ( d0r * br ) - ( d0i * bi );
			ti = ( d0r * bi ) + ( d0i * br );
		} else {
			tr = br;
			ti = bi;
		}
		pa = pa0;
		pl = pb0 + ( j * eb2 );
		for ( l = 0; l < nl; l++ ) {
			ar = Av[ pa ];
			ai = cs * Av[ pa + 1 ];
			if ( right ) {
				er = ( alphaR * ar ) - ( alphaI * ai );
				ai = ( alphaR * ai ) + ( alphaI * ar );
				ar = er;
			}
			er = Bv[ pl ];
			ei = Bv[ pl + 1 ];
			tr += ( ar * er ) - ( ai * ei );
			ti += ( ar * ei ) + ( ai * er );
			pa += sa;
			pl += sb;
		}
		if ( zs && ( tr === 0.0 || ti === 0.0 ) ) {
			exactElem( i, j, nr, eup, desc, nounit, right, notrans, alphaR, alphaI, Av, ea1, ea2, oA, cs, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
			tr = EX[ 0 ];
			ti = EX[ 1 ];
		}
		if ( !right && !notrans ) {
			Bv[ pb ] = ( alphaR * tr ) - ( alphaI * ti );
			Bv[ pb + 1 ] = ( alphaR * ti ) + ( alphaI * tr );
		} else {
			Bv[ pb ] = tr;
			Bv[ pb + 1 ] = ti;
		}
	}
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
* -   Each element is summed in the reference's order (CONVENTIONS X8): from
*     its diagonal term, one complex product per term, in the reference's
*     direction, with `alpha` where the reference applies it (B scaled first on
*     the left with no transpose, the sum scaled last on the left with a
*     transpose, `alpha*op(A)` packed per tile row on the right).
* -   The reference's skips (ticket 0156): the scaling by (1,0) is skipped in
*     the tile; a skipped zero term changes a finite result only in the sign
*     of a zero part, which is recomputed with the skips (`exactElem`); calls
*     where an Inf or NaN reaches a skipped product run `referenceOrder`.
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
	let eup, ea1, ea2, eb1, eb2, nr, nc, pd, pa, pa0, pa1, pb, pb0, pb1;
	let pw, ar, ai, br, bi, tr, i0, i, j, l, t;

	// Uniform part: count, first term, steps, operand array (A, or the packed strip) and strip bookkeeping:
	let nl, qa, lb, sa, sb, X, dq, sq, xcs, kc, nch, jw, jb, je, ch, ln, pac, pbc, pbn, q, q0, two, m0, m1, zs;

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
	// takes the scaling skip, and adds the zero terms, which with finite data
	// changes at most the sign of a zero part: such parts are recomputed with
	// the skips (`exactElem`). With an Inf or NaN part the skips decide the
	// result (0*Inf = NaN, (1,0)*(Inf,0) = (Inf,NaN)); such calls run the
	// reference order instead: a non-finite alpha, an Inf or
	// NaN in the part of A that is read, or on the right an Inf or NaN in B
	// next to a (0,0) in A's strict triangle or a skipped scaling.
	if ( eup ) {
		l = scanTriangle( nr, nounit, side !== 'left', Av, ea1, ea2, oA );
	} else {
		l = scanTriangle( nr, nounit, side !== 'left', Av, ea2, ea1, oA );
	}
	zs = ( l === 1 && side !== 'left' ); // the right side may skip a (0,0) in A's strict triangle
	if ( l !== 2 && side !== 'left' && ( l === 1 || ( transa !== 'no-transpose' && skipsScaling( N, nounit, alphaR, alphaI, conjSign, Av, ( strideA1 + strideA2 ) * 2, oA ) ) ) ) { // eslint-disable-line max-len
		l = ( hasNonFinite( M, N, Bv, strideB1 * 2, strideB2 * 2, oB ) ) ? 2 : 0;
	}
	if ( alphaR - alphaR !== 0.0 || alphaI - alphaI !== 0.0 || l === 2 ) {
		referenceOrder( side, uplo, transa, diag, M, N, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB ); // eslint-disable-line max-len
		return B;
	}


	// The reference's order (CONVENTIONS X8): each element's sum starts at its diagonal term and adds one complex
	// product per term, in the reference's direction; the 2x2 tile only shares the loads. Where alpha sits:
	const left = ( side === 'left' );
	const right = !left;
	const f2 = ( left && transa !== 'no-transpose' ); // B(I,J) = ALPHA*TEMP at the end
	const desc = ( left === ( transa === 'no-transpose' ) ); // an effective lower row sums away from the diagonal
	const cornerFirst = ( eup || desc );
	const notrans = ( transa === 'no-transpose' );
	const dmul = ( nounit || right );
	if ( left && notrans ) {
		// TEMP = ALPHA*B(K,J) for every term: scale B once, leaving the (0,0) entries the reference skips as they are.
		// A product is (0,0) for a nonzero b only by underflow, and the reference does not skip it: from there on the
		// column runs in the reference's order (`leftColumn`), the columns after it too (B is not yet touched there),
		// and the tiled path takes the columns before it.
		for ( j = 0; j < N; j++ ) {
			pb = oB + ( j * eb2 );
			for ( i = 0; i < M; i++ ) {
				br = Bv[ pb ];
				bi = Bv[ pb + 1 ];
				ar = ( alphaR * br ) - ( alphaI * bi );
				ai = ( alphaR * bi ) + ( alphaI * br );
				if ( ar === 0.0 && ai === 0.0 ) {
					if ( br !== 0.0 || bi !== 0.0 ) {
						leftColumn( eup, nounit, M, i, alphaR, alphaI, Av, ea1, ea2, oA, Bv, eb1, oB + ( j * eb2 ) );
						referenceOrder( side, uplo, transa, diag, M, N - j - 1, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + ( ( j + 1 ) * strideB2 ) ); // eslint-disable-line max-len
						nc = j;
						j = N;
						break;
					}
					zs = true;
				} else {
					Bv[ pb ] = ar;
					Bv[ pb + 1 ] = ai;
				}
				pb += eb1;
			}
		}
	}

	const mb = nr - ( nr % 2 );
	const nt = mb / 2;

	// An edge tile (one column) computes its second column from these (or the previous tile's) values, not stored:
	b01r = 0.0;
	b01i = 0.0;
	b11r = 0.0;
	b11i = 0.0;

	// Effective lower: bottom-up, so the remainder row goes first (it reads only rows above itself, still old).
	if ( !eup && mb < nr ) {
		singleRow( mb, nr, nc, eup, desc, nounit, right, notrans, zs, alphaR, alphaI, Av, ea1, ea2, oA, conjSign, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
	}
	for ( t = 0; t < nt; t++ ) {
		// Effective upper: top-down 2-row tiles; lower: bottom-up. Every row a tile reads is still old.
		i0 = ( eup ) ? 2 * t : mb - 2 - ( 2 * t );
		pd = oA + ( i0 * ( ea1 + ea2 ) );

		// The tile's triangular corner (T(i0,i0+1) upper, T(i0+1,i0) lower) and diagonal, times alpha on the right:
		pa = ( eup ) ? pd + ea2 : pd + ea1;
		ar = Av[ pa ];
		ai = conjSign * Av[ pa + 1 ];
		if ( nounit ) {
			d0r = Av[ pd ];
			d0i = conjSign * Av[ pd + 1 ];
			d1r = Av[ pd + ea1 + ea2 ];
			d1i = conjSign * Av[ pd + ea1 + ea2 + 1 ];
			if ( right ) {
				tr = d0r;
				d0r = ( alphaR * tr ) - ( alphaI * d0i );
				d0i = ( alphaR * d0i ) + ( alphaI * tr );
				tr = d1r;
				d1r = ( alphaR * tr ) - ( alphaI * d1i );
				d1i = ( alphaR * d1i ) + ( alphaI * tr );
			}
		} else {
			// A unit diagonal contributes alpha*b on the right; on the left B is copied (d unused):
			d0r = alphaR;
			d0i = alphaI;
			d1r = alphaR;
			d1i = alphaI;
		}
		if ( right ) {
			t01r = ( alphaR * ar ) - ( alphaI * ai );
			t01i = ( alphaR * ai ) + ( alphaI * ar );
		} else {
			t01r = ar;
			t01i = ai;
		}

		// The reference skips a scaling by (1,0) on the right with a transpose (`IF (TEMP.NE.ONE)`):
		m0 = dmul && !( right && !notrans && d0r === 1.0 && d0i === 0.0 );
		m1 = dmul && !( right && !notrans && d1r === 1.0 && d1i === 0.0 );

		// The uniform part: its first term (row lb of B), and the steps along A's row and B's column:
		if ( eup ) {
			nl = nr - i0 - 2;
			qa = pd + ( 2 * ea2 );
			lb = i0 + 2;
			sa = ea2;
			sb = eb1;
		} else if ( desc ) {
			nl = i0;
			qa = pd - ea2;
			lb = i0 - 1;
			sa = -ea2;
			sb = -eb1;
		} else {
			nl = i0;
			qa = oA + ( i0 * ea1 );
			lb = 0;
			sa = ea2;
			sb = eb1;
		}
		if ( right ) {
			// Factors alpha*op(A) are packed per strip of at most KC terms; a longer row runs JC columns at a time,
			// carrying the partial sums in PART between strips.
			X = PACK;
			dq = 2;
			sq = 4;
			xcs = 1.0;
			kc = KC;
			nch = Math.max( 1, Math.ceil( nl / KC ) );
		} else {
			X = Av;
			dq = ea1;
			sq = sa;
			xcs = conjSign;
			kc = nl;
			nch = 1;
		}
		jw = ( nch === 1 ) ? nc : JC;
		for ( jb = 0; jb < nc; jb += jw ) {
			je = Math.min( jb + jw, nc );

			// Strip starts in A and B, advanced by addition (a product `0*step` with a negative step is -0, which V8
			// would carry as a double index):
			pac = qa;
			pbc = oB + ( lb * eb1 );
			for ( ch = 0; ch < nch; ch++ ) {
				ln = Math.min( nl - ( ch * kc ), kc );
				pbn = pbc;
				if ( right ) {
					pa = pac;
					for ( q = 0; q < 4 * ln; q += 4 ) {
						ar = Av[ pa ];
						ai = conjSign * Av[ pa + 1 ];
						PACK[ q ] = ( alphaR * ar ) - ( alphaI * ai );
						PACK[ q + 1 ] = ( alphaR * ai ) + ( alphaI * ar );
						ar = Av[ pa + ea1 ];
						ai = conjSign * Av[ pa + ea1 + 1 ];
						PACK[ q + 2 ] = ( alphaR * ar ) - ( alphaI * ai );
						PACK[ q + 3 ] = ( alphaR * ai ) + ( alphaI * ar );
						pa += sa;
						pbn += sb;
					}
					q0 = 0;
				} else {
					q0 = pac;
				}
				for ( j = jb; j < je; j += 2 ) {
					two = ( j + 1 < je );
					pb = oB + ( i0 * eb1 ) + ( j * eb2 );
					if ( ch === 0 ) {
						b00r = Bv[ pb ]; b00i = Bv[ pb + 1 ];
						b10r = Bv[ pb + eb1 ]; b10i = Bv[ pb + eb1 + 1 ];
						if ( two ) {
							b01r = Bv[ pb + eb2 ]; b01i = Bv[ pb + eb2 + 1 ];
							b11r = Bv[ pb + eb2 + eb1 ]; b11i = Bv[ pb + eb2 + eb1 + 1 ];
						}
						c00r = b00r; c00i = b00i; c01r = b01r; c01i = b01i;
						c10r = b10r; c10i = b10i; c11r = b11r; c11i = b11i;
						if ( m0 ) {
							c00r = ( d0r * b00r ) - ( d0i * b00i ); c00i = ( d0r * b00i ) + ( d0i * b00r );
							c01r = ( d0r * b01r ) - ( d0i * b01i ); c01i = ( d0r * b01i ) + ( d0i * b01r );
						}
						if ( m1 ) {
							c10r = ( d1r * b10r ) - ( d1i * b10i ); c10i = ( d1r * b10i ) + ( d1i * b10r );
							c11r = ( d1r * b11r ) - ( d1i * b11i ); c11i = ( d1r * b11i ) + ( d1i * b11r );
						}
						if ( eup ) {
							c00r += ( t01r * b10r ) - ( t01i * b10i ); c00i += ( t01r * b10i ) + ( t01i * b10r );
							c01r += ( t01r * b11r ) - ( t01i * b11i ); c01i += ( t01r * b11i ) + ( t01i * b11r );
						} else if ( desc ) {
							c10r += ( t01r * b00r ) - ( t01i * b00i ); c10i += ( t01r * b00i ) + ( t01i * b00r );
							c11r += ( t01r * b01r ) - ( t01i * b01i ); c11i += ( t01r * b01i ) + ( t01i * b01r );
						}
					} else {
						pw = 4 * ( j - jb );
						c00r = PART[ pw ]; c00i = PART[ pw + 1 ]; c10r = PART[ pw + 2 ]; c10i = PART[ pw + 3 ];
						c01r = PART[ pw + 4 ]; c01i = PART[ pw + 5 ]; c11r = PART[ pw + 6 ]; c11i = PART[ pw + 7 ];
					}
					pa0 = q0;
					pa1 = q0 + dq;
					pb0 = pbc + ( j * eb2 );
					if ( two ) {
						pb1 = pb0 + eb2;
						for ( l = 0; l < ln; l++ ) {
							a0r = X[ pa0 ]; a0i = xcs * X[ pa0 + 1 ];
							a1r = X[ pa1 ]; a1i = xcs * X[ pa1 + 1 ];
							e0r = Bv[ pb0 ]; e0i = Bv[ pb0 + 1 ];
							e1r = Bv[ pb1 ]; e1i = Bv[ pb1 + 1 ];
							c00r += ( a0r * e0r ) - ( a0i * e0i ); c00i += ( a0r * e0i ) + ( a0i * e0r );
							c01r += ( a0r * e1r ) - ( a0i * e1i ); c01i += ( a0r * e1i ) + ( a0i * e1r );
							c10r += ( a1r * e0r ) - ( a1i * e0i ); c10i += ( a1r * e0i ) + ( a1i * e0r );
							c11r += ( a1r * e1r ) - ( a1i * e1i ); c11i += ( a1r * e1i ) + ( a1i * e1r );
							pa0 += sq; pa1 += sq;
							pb0 += sb; pb1 += sb;
						}
					} else {
						for ( l = 0; l < ln; l++ ) {
							a0r = X[ pa0 ]; a0i = xcs * X[ pa0 + 1 ];
							a1r = X[ pa1 ]; a1i = xcs * X[ pa1 + 1 ];
							e0r = Bv[ pb0 ]; e0i = Bv[ pb0 + 1 ];
							c00r += ( a0r * e0r ) - ( a0i * e0i ); c00i += ( a0r * e0i ) + ( a0i * e0r );
							c10r += ( a1r * e0r ) - ( a1i * e0i ); c10i += ( a1r * e0i ) + ( a1i * e0r );
							pa0 += sq; pa1 += sq;
							pb0 += sb;
						}
					}
					if ( ch < nch - 1 ) {
						pw = 4 * ( j - jb );
						PART[ pw ] = c00r; PART[ pw + 1 ] = c00i; PART[ pw + 2 ] = c10r; PART[ pw + 3 ] = c10i;
						PART[ pw + 4 ] = c01r; PART[ pw + 5 ] = c01i; PART[ pw + 6 ] = c11r; PART[ pw + 7 ] = c11i;
						continue;
					}
					if ( !cornerFirst ) {
						// Ascending lower: the corner is the last term (B's rows i0 are still old here).
						b00r = Bv[ pb ]; b00i = Bv[ pb + 1 ];
						c10r += ( t01r * b00r ) - ( t01i * b00i ); c10i += ( t01r * b00i ) + ( t01i * b00r );
						if ( two ) {
							b01r = Bv[ pb + eb2 ]; b01i = Bv[ pb + eb2 + 1 ];
							c11r += ( t01r * b01r ) - ( t01i * b01i ); c11i += ( t01r * b01i ) + ( t01i * b01r );
						}
					}
					if ( zs ) {
						// A zero part may owe its sign to a term the reference skips: recompute it with the skips (B's
						// rows here are all still old).
						if ( c00r === 0.0 || c00i === 0.0 ) {
							exactElem( i0, j, nr, eup, desc, nounit, right, notrans, alphaR, alphaI, Av, ea1, ea2, oA, conjSign, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
							c00r = EX[ 0 ]; c00i = EX[ 1 ];
						}
						if ( c10r === 0.0 || c10i === 0.0 ) {
							exactElem( i0 + 1, j, nr, eup, desc, nounit, right, notrans, alphaR, alphaI, Av, ea1, ea2, oA, conjSign, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
							c10r = EX[ 0 ]; c10i = EX[ 1 ];
						}
						if ( two && ( c01r === 0.0 || c01i === 0.0 ) ) {
							exactElem( i0, j + 1, nr, eup, desc, nounit, right, notrans, alphaR, alphaI, Av, ea1, ea2, oA, conjSign, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
							c01r = EX[ 0 ]; c01i = EX[ 1 ];
						}
						if ( two && ( c11r === 0.0 || c11i === 0.0 ) ) {
							exactElem( i0 + 1, j + 1, nr, eup, desc, nounit, right, notrans, alphaR, alphaI, Av, ea1, ea2, oA, conjSign, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
							c11r = EX[ 0 ]; c11i = EX[ 1 ];
						}
					}
					if ( f2 ) {
						tr = c00r; c00r = ( alphaR * tr ) - ( alphaI * c00i ); c00i = ( alphaR * c00i ) + ( alphaI * tr );
						tr = c10r; c10r = ( alphaR * tr ) - ( alphaI * c10i ); c10i = ( alphaR * c10i ) + ( alphaI * tr );
						tr = c01r; c01r = ( alphaR * tr ) - ( alphaI * c01i ); c01i = ( alphaR * c01i ) + ( alphaI * tr );
						tr = c11r; c11r = ( alphaR * tr ) - ( alphaI * c11i ); c11i = ( alphaR * c11i ) + ( alphaI * tr );
					}
					Bv[ pb ] = c00r; Bv[ pb + 1 ] = c00i;
					Bv[ pb + eb1 ] = c10r; Bv[ pb + eb1 + 1 ] = c10i;
					if ( two ) {
						Bv[ pb + eb2 ] = c01r; Bv[ pb + eb2 + 1 ] = c01i;
						Bv[ pb + eb2 + eb1 ] = c11r; Bv[ pb + eb2 + eb1 + 1 ] = c11i;
					}
				}
				pac = pa;
				pbc = pbn;
			}
		}
	}
	if ( eup && mb < nr ) {
		singleRow( mb, nr, nc, eup, desc, nounit, right, notrans, zs, alphaR, alphaI, Av, ea1, ea2, oA, conjSign, Bv, eb1, eb2, oB ); // eslint-disable-line max-len
	}
	return B;
}




// EXPORTS //

export default ztrmm;
