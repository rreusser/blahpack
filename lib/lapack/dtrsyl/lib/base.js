/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines, max-lines-per-function */

// MODULES //

import { maxnum } from '../../../util.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dlange from '../../dlange/lib/base.js';
import dlaln2 from '../../dlaln2/lib/base.js';
import dlasy2 from '../../dlasy2/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

const EPS = dlamch( 'precision' );
const SMLNUM = dlamch( 'safe-minimum' );

// Scratch arrays for dlaln2 and dlasy2
const VEC = new Float64Array( 4 );  // 2x2 column-major
const X = new Float64Array( 4 );    // 2x2 column-major
const SCALOC_ARR = new Float64Array( 1 );
const XNORM_ARR = new Float64Array( 1 );
const DUM = new Float64Array( 1 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const XNORM = new Float64Array( 1 );


// MAIN //

/**
* Solves the real Sylvester matrix equation: op(A)·X + X·op(B) = scale·C or op(A)·X - X·op(B) = scale·C.
*
*   op(A) · X + ISGN · X · op(B) = scale · C
*
* where op(A) = A or A**T, A and B are upper quasi-triangular, and
* scale is an output scale factor set <= 1 to avoid overflow in X.
*
* @private
* @param {TransposeOperation} trana - `'no-transpose'` or `'transpose'` of A
* @param {TransposeOperation} tranb - `'no-transpose'` or `'transpose'` of B
* @param {integer} isgn - +1 or -1
* @param {NonNegativeInteger} M - number of rows in A and C
* @param {NonNegativeInteger} N - number of columns in B and C
* @param {Float64Array} A - M-by-M upper quasi-triangular matrix
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - N-by-N upper quasi-triangular matrix
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} C - M-by-N right-hand side, overwritten with solution X
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - starting index for C
* @param {Float64Array} scale - output: scale[0] is the scaling factor
* @returns {integer} info (0 = success, 1 = A and B have common or close eigenvalues)
*/
function dtrsyl( trana, tranb, isgn, M, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, C, strideC1, strideC2, offsetC, scale ) {
	const scaleOut = SCALE_OUT;
	const xnorm = XNORM;
	let scaloc, lnext, knext, info, suml, sumr, da11, a11, res, db, k1, k2, l1;
	let l2, k, l, j;

	const notrna = ( trana === 'no-transpose' );
	const notrnb = ( tranb === 'no-transpose' );

	info = 0;

	// Quick return
	scale[ 0 ] = ONE;
	if ( M === 0 || N === 0 ) {
		return info;
	}

	// Set up constants
	const smlnum = SMLNUM * ( M * N ) / EPS;
	const bignum = ONE / smlnum;

	const smin = maxnum( maxnum( smlnum, EPS * dlange( 'max', M, M, A, strideA1, strideA2, offsetA, DUM, 1, 0 ) ), EPS * dlange( 'max', N, N, B, strideB1, strideB2, offsetB, DUM, 1, 0 ) );

	const sgn = isgn;

	if ( notrna && notrnb ) {
		// Solve A*X + ISGN*X*B = scale*C
		// The (K,L) block is determined by back-substitution for:
		// Rows K..K2 and columns L..L2

		lnext = 0;
		for ( l = 0; l < N; l++ ) {
			if ( l < lnext ) {
				continue;
			}
			if ( l === N - 1 ) {
				l1 = l;
				l2 = l;
			} else if ( B[ offsetB + (l + 1) * strideB1 + l * strideB2 ] !== ZERO ) {
				l1 = l;
				l2 = l + 1;
				lnext = l + 2;
			} else {
				l1 = l;
				l2 = l;
				lnext = l + 1;
			}

			knext = M - 1;
			for ( k = M - 1; k >= 0; k-- ) {
				if ( k > knext ) {
					continue;
				}
				if ( k === 0 ) {
					k1 = k;
					k2 = k;
				} else if ( A[ offsetA + k * strideA1 + (k - 1) * strideA2 ] !== ZERO ) {
					k1 = k - 1;
					k2 = k;
					knext = k - 2;
				} else {
					k1 = k;
					k2 = k;
					knext = k - 1;
				}

				if ( l1 === l2 && k1 === k2 ) {
					suml = ddot( M - k1 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k1 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k1 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );
					scaloc = ONE;

					a11 = A[ offsetA + k1 * strideA1 + k1 * strideA2 ] + sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ];
					da11 = Math.abs( a11 );
					if ( da11 <= smin ) {
						a11 = smin;
						da11 = smin;
						info = 1;
					}
					db = Math.abs( VEC[ 0 ] );
					if ( da11 < ONE && db > ONE ) {
						if ( db > bignum * da11 ) {
							scaloc = ONE / db;
						}
					}
					X[ 0 ] = ( VEC[ 0 ] * scaloc ) / a11;

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
				} else if ( l1 === l2 && k1 !== k2 ) {
					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k2 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k2 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					// VEC is 2x1 column-major: VEC[0]=row0, VEC[1]=row1
					res = dlaln2( false, 2, 1, smin, ONE, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, ONE, ONE, VEC, 1, 2, 0, -sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 === k2 ) {
					suml = ddot( M - k1 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k1 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k1 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = sgn * ( C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr ) );

					suml = ddot( M - k1 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k1 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k1 + 1, M - 1) * strideC1 + l2 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l2 * strideB2 );
					VEC[ 1 ] = sgn * ( C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr ) );

					res = dlaln2( true, 2, 1, smin, ONE, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, ONE, ONE, VEC, 1, 2, 0, -sgn * A[ offsetA + k1 * strideA1 + k1 * strideA2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 !== k2 ) {
					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l2 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l2 * strideB2 );
					VEC[ 2 ] = C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k2 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k2 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k2 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l2 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k2 * strideC1, B, strideB1, offsetB + l2 * strideB2 );
					VEC[ 3 ] = C[ offsetC + k2 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					// VEC is 2x2 column-major with stride 2
					// DLASY2's IERR (not its scale factor) flags a perturbed, nearly singular solve.
					if ( dlasy2( false, false, isgn, 2, 2, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, VEC, 1, 2, 0, SCALOC_ARR, X, 1, 2, 0, XNORM_ARR ) !== 0 ) {
						info = 1;
					}
					scaloc = SCALOC_ARR[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 2 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
					C[ offsetC + k2 * strideC1 + l2 * strideC2 ] = X[ 3 ];
				}
			}
		}
	} else if ( !notrna && notrnb ) {
		// Solve A**T*X + ISGN*X*B = scale*C
		// Rows forward, columns forward

		lnext = 0;
		for ( l = 0; l < N; l++ ) {
			if ( l < lnext ) {
				continue;
			}
			if ( l === N - 1 ) {
				l1 = l;
				l2 = l;
			} else if ( B[ offsetB + (l + 1) * strideB1 + l * strideB2 ] !== ZERO ) {
				l1 = l;
				l2 = l + 1;
				lnext = l + 2;
			} else {
				l1 = l;
				l2 = l;
				lnext = l + 1;
			}

			knext = 0;
			for ( k = 0; k < M; k++ ) {
				if ( k < knext ) {
					continue;
				}
				if ( k === M - 1 ) {
					k1 = k;
					k2 = k;
				} else if ( A[ offsetA + (k + 1) * strideA1 + k * strideA2 ] !== ZERO ) {
					k1 = k;
					k2 = k + 1;
					knext = k + 2;
				} else {
					k1 = k;
					k2 = k;
					knext = k + 1;
				}

				if ( l1 === l2 && k1 === k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );
					scaloc = ONE;

					a11 = A[ offsetA + k1 * strideA1 + k1 * strideA2 ] + sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ];
					da11 = Math.abs( a11 );
					if ( da11 <= smin ) {
						a11 = smin;
						da11 = smin;
						info = 1;
					}
					db = Math.abs( VEC[ 0 ] );
					if ( da11 < ONE && db > ONE ) {
						if ( db > bignum * da11 ) {
							scaloc = ONE / db;
						}
					}
					X[ 0 ] = ( VEC[ 0 ] * scaloc ) / a11;

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
				} else if ( l1 === l2 && k1 !== k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k2 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k2 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					res = dlaln2( true, 2, 1, smin, ONE, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, ONE, ONE, VEC, 1, 2, 0, -sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 === k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = sgn * ( C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr ) );

					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l2 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l2 * strideB2 );
					VEC[ 1 ] = sgn * ( C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr ) );

					res = dlaln2( true, 2, 1, smin, ONE, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, ONE, ONE, VEC, 1, 2, 0, -sgn * A[ offsetA + k1 * strideA1 + k1 * strideA2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 !== k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l2 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k1 * strideC1, B, strideB1, offsetB + l2 * strideB2 );
					VEC[ 2 ] = C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k2 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k2 * strideC1, B, strideB1, offsetB + l1 * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k2 * strideA2, C, strideC1, offsetC + l2 * strideC2 );
					sumr = ddot( l1, C, strideC2, offsetC + k2 * strideC1, B, strideB1, offsetB + l2 * strideB2 );
					VEC[ 3 ] = C[ offsetC + k2 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					// DLASY2's IERR (not its scale factor) flags a perturbed, nearly singular solve.
					if ( dlasy2( true, false, isgn, 2, 2, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, VEC, 1, 2, 0, SCALOC_ARR, X, 1, 2, 0, XNORM_ARR ) !== 0 ) {
						info = 1;
					}
					scaloc = SCALOC_ARR[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 2 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
					C[ offsetC + k2 * strideC1 + l2 * strideC2 ] = X[ 3 ];
				}
			}
		}
	} else if ( !notrna && !notrnb ) {
		// Solve A**T*X + ISGN*X*B**T = scale*C
		// Rows forward, columns backward

		lnext = N - 1;
		for ( l = N - 1; l >= 0; l-- ) {
			if ( l > lnext ) {
				continue;
			}
			if ( l === 0 ) {
				l1 = l;
				l2 = l;
			} else if ( B[ offsetB + l * strideB1 + (l - 1) * strideB2 ] !== ZERO ) {
				l1 = l - 1;
				l2 = l;
				lnext = l - 2;
			} else {
				l1 = l;
				l2 = l;
				lnext = l - 1;
			}

			knext = 0;
			for ( k = 0; k < M; k++ ) {
				if ( k < knext ) {
					continue;
				}
				if ( k === M - 1 ) {
					k1 = k;
					k2 = k;
				} else if ( A[ offsetA + (k + 1) * strideA1 + k * strideA2 ] !== ZERO ) {
					k1 = k;
					k2 = k + 1;
					knext = k + 2;
				} else {
					k1 = k;
					k2 = k;
					knext = k + 1;
				}

				if ( l1 === l2 && k1 === k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( N - l1 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l1 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l1 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );
					scaloc = ONE;

					a11 = A[ offsetA + k1 * strideA1 + k1 * strideA2 ] + sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ];
					da11 = Math.abs( a11 );
					if ( da11 <= smin ) {
						a11 = smin;
						da11 = smin;
						info = 1;
					}
					db = Math.abs( VEC[ 0 ] );
					if ( da11 < ONE && db > ONE ) {
						if ( db > bignum * da11 ) {
							scaloc = ONE / db;
						}
					}
					X[ 0 ] = ( VEC[ 0 ] * scaloc ) / a11;

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
				} else if ( l1 === l2 && k1 !== k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k2 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k2 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					res = dlaln2( true, 2, 1, smin, ONE, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, ONE, ONE, VEC, 1, 2, 0, -sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 === k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = sgn * ( C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr ) );

					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l2 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l2 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 1 ] = sgn * ( C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr ) );

					res = dlaln2( false, 2, 1, smin, ONE, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, ONE, ONE, VEC, 1, 2, 0, -sgn * A[ offsetA + k1 * strideA1 + k1 * strideA2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 !== k2 ) {
					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k1 * strideA2, C, strideC1, offsetC + l2 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l2 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 2 ] = C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k2 * strideA2, C, strideC1, offsetC + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k2 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( k1, A, strideA1, offsetA + k2 * strideA2, C, strideC1, offsetC + l2 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k2 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l2 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 3 ] = C[ offsetC + k2 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					// DLASY2's IERR (not its scale factor) flags a perturbed, nearly singular solve.
					if ( dlasy2( true, true, isgn, 2, 2, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, VEC, 1, 2, 0, SCALOC_ARR, X, 1, 2, 0, XNORM_ARR ) !== 0 ) {
						info = 1;
					}
					scaloc = SCALOC_ARR[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 2 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
					C[ offsetC + k2 * strideC1 + l2 * strideC2 ] = X[ 3 ];
				}
			}
		}
	} else if ( notrna && !notrnb ) {
		// Solve A*X + ISGN*X*B**T = scale*C
		// Rows backward, columns backward

		lnext = N - 1;
		for ( l = N - 1; l >= 0; l-- ) {
			if ( l > lnext ) {
				continue;
			}
			if ( l === 0 ) {
				l1 = l;
				l2 = l;
			} else if ( B[ offsetB + l * strideB1 + (l - 1) * strideB2 ] !== ZERO ) {
				l1 = l - 1;
				l2 = l;
				lnext = l - 2;
			} else {
				l1 = l;
				l2 = l;
				lnext = l - 1;
			}

			knext = M - 1;
			for ( k = M - 1; k >= 0; k-- ) {
				if ( k > knext ) {
					continue;
				}
				if ( k === 0 ) {
					k1 = k;
					k2 = k;
				} else if ( A[ offsetA + k * strideA1 + (k - 1) * strideA2 ] !== ZERO ) {
					k1 = k - 1;
					k2 = k;
					knext = k - 2;
				} else {
					k1 = k;
					k2 = k;
					knext = k - 1;
				}

				if ( l1 === l2 && k1 === k2 ) {
					suml = ddot( M - k1 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k1 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k1 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( N - l1 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l1 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l1 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );
					scaloc = ONE;

					a11 = A[ offsetA + k1 * strideA1 + k1 * strideA2 ] + sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ];
					da11 = Math.abs( a11 );
					if ( da11 <= smin ) {
						a11 = smin;
						da11 = smin;
						info = 1;
					}
					db = Math.abs( VEC[ 0 ] );
					if ( da11 < ONE && db > ONE ) {
						if ( db > bignum * da11 ) {
							scaloc = ONE / db;
						}
					}
					X[ 0 ] = ( VEC[ 0 ] * scaloc ) / a11;

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
				} else if ( l1 === l2 && k1 !== k2 ) {
					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k2 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k2 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					res = dlaln2( false, 2, 1, smin, ONE, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, ONE, ONE, VEC, 1, 2, 0, -sgn * B[ offsetB + l1 * strideB1 + l1 * strideB2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 === k2 ) {
					suml = ddot( M - k1 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k1 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k1 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = sgn * ( C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr ) );

					suml = ddot( M - k1 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k1 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k1 + 1, M - 1) * strideC1 + l2 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l2 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 1 ] = sgn * ( C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr ) );

					res = dlaln2( false, 2, 1, smin, ONE, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, ONE, ONE, VEC, 1, 2, 0, -sgn * A[ offsetA + k1 * strideA1 + k1 * strideA2 ], ZERO, X, 1, 2, 0, scaleOut, xnorm );
					if ( res !== 0 ) {
						info = 1;
					}
					scaloc = scaleOut[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 1 ];
				} else if ( l1 !== l2 && k1 !== k2 ) {
					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 0 ] = C[ offsetC + k1 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k1 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l2 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k1 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l2 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 2 ] = C[ offsetC + k1 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k2 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l1 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k2 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l1 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 1 ] = C[ offsetC + k2 * strideC1 + l1 * strideC2 ] - ( suml + sgn * sumr );

					suml = ddot( M - k2 - 1, A, strideA2, offsetA + k2 * strideA1 + Math.min(k2 + 1, M - 1) * strideA2, C, strideC1, offsetC + Math.min(k2 + 1, M - 1) * strideC1 + l2 * strideC2 );
					sumr = ddot( N - l2 - 1, C, strideC2, offsetC + k2 * strideC1 + Math.min(l2 + 1, N - 1) * strideC2, B, strideB2, offsetB + l2 * strideB1 + Math.min(l2 + 1, N - 1) * strideB2 );
					VEC[ 3 ] = C[ offsetC + k2 * strideC1 + l2 * strideC2 ] - ( suml + sgn * sumr );

					// DLASY2's IERR (not its scale factor) flags a perturbed, nearly singular solve.
					if ( dlasy2( false, true, isgn, 2, 2, A, strideA1, strideA2, offsetA + k1 * strideA1 + k1 * strideA2, B, strideB1, strideB2, offsetB + l1 * strideB1 + l1 * strideB2, VEC, 1, 2, 0, SCALOC_ARR, X, 1, 2, 0, XNORM_ARR ) !== 0 ) {
						info = 1;
					}
					scaloc = SCALOC_ARR[ 0 ];

					if ( scaloc !== ONE ) {
						for ( j = 0; j < N; j++ ) {
							dscal( M, scaloc, C, strideC1, offsetC + j * strideC2 );
						}
						scale[ 0 ] *= scaloc;
					}
					C[ offsetC + k1 * strideC1 + l1 * strideC2 ] = X[ 0 ];
					C[ offsetC + k1 * strideC1 + l2 * strideC2 ] = X[ 2 ];
					C[ offsetC + k2 * strideC1 + l1 * strideC2 ] = X[ 1 ];
					C[ offsetC + k2 * strideC1 + l2 * strideC2 ] = X[ 3 ];
				}
			}
		}
	}

	return info;
}


// EXPORTS //

export default dtrsyl;
