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

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Computes the value of a matrix norm for a complex triangular or trapezoidal matrix.
*
* Supports norms: `'max'`, `'one-norm'`, `'inf-norm'`, `'frobenius'`.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - norm type: `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} M - rows
* @param {NonNegativeInteger} N - columns
* @param {Complex128Array} A - complex matrix
* @param {integer} strideA1 - first dimension stride (in complex elements)
* @param {integer} strideA2 - second dimension stride (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Float64Array} WORK - workspace (length >= M for `'inf-norm'`, real)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function zlantr( norm, uplo, diag, M, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let value, scale, temp, sum, ai, wi, i, j;

	const mn = ( M < N ) ? M : N;

	if ( mn === 0 ) {
		return 0.0;
	}

	// Get Float64 view and convert strides/offset from complex elements to doubles
	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;

	const udiag = ( diag === 'unit' );

	if ( norm === 'max' ) {
		// Find max(abs(A(i,j)))
		if ( udiag ) {
			value = 1.0;
			if ( uplo === 'upper' ) {
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 );

					// i from 0 to min(M, j) - 1 (i.e. rows above the diagonal)
					for ( i = 0; i < M && i < j; i++ ) {
						temp = hypot( Av[ ai ], Av[ ai + 1 ] );
						if ( value < temp || temp !== temp ) {
							value = temp;
						}
						ai += sa1;
					}
				}
			} else {
				// Lower
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 ) + ( ( j + 1 ) * sa1 );
					for ( i = j + 1; i < M; i++ ) {
						temp = hypot( Av[ ai ], Av[ ai + 1 ] );
						if ( value < temp || temp !== temp ) {
							value = temp;
						}
						ai += sa1;
					}
				}
			}
		} else {
			value = 0.0;
			if ( uplo === 'upper' ) {
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 );

					// i from 0 to min(M, j+1) - 1 (includes diagonal)
					for ( i = 0; i < M && i <= j; i++ ) {
						temp = hypot( Av[ ai ], Av[ ai + 1 ] );
						if ( value < temp || temp !== temp ) {
							value = temp;
						}
						ai += sa1;
					}
				}
			} else {
				// Lower
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 ) + ( j * sa1 );
					for ( i = j; i < M; i++ ) {
						temp = hypot( Av[ ai ], Av[ ai + 1 ] );
						if ( value < temp || temp !== temp ) {
							value = temp;
						}
						ai += sa1;
					}
				}
			}
		}
	} else if ( norm === 'one-norm' ) {
		// One-norm: maximum column sum of abs values
		value = 0.0;
		if ( uplo === 'upper' ) {
			for ( j = 0; j < N; j++ ) {
				if ( udiag && j < M ) {
					// Unit diagonal: start sum at 1.0, skip diagonal element
					sum = 1.0;
					ai = oA + ( j * sa2 );
					for ( i = 0; i < j; i++ ) {
						sum += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				} else {
					sum = 0.0;
					ai = oA + ( j * sa2 );
					for ( i = 0; i < M && i <= j; i++ ) {
						sum += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				}
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		} else {
			// Lower
			for ( j = 0; j < N; j++ ) {
				if ( udiag ) {
					sum = 1.0;
					ai = oA + ( j * sa2 ) + ( ( j + 1 ) * sa1 );
					for ( i = j + 1; i < M; i++ ) {
						sum += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				} else {
					sum = 0.0;
					ai = oA + ( j * sa2 ) + ( j * sa1 );
					for ( i = j; i < M; i++ ) {
						sum += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				}
				if ( value < sum || sum !== sum ) {
					value = sum;
				}
			}
		}
	} else if ( norm === 'inf-norm' ) {
		// Infinity-norm: maximum row sum of abs values
		if ( uplo === 'upper' ) {
			if ( udiag ) {
				for ( i = 0; i < M; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 1.0;
				}
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 );
					for ( i = 0; i < M && i < j; i++ ) {
						wi = offsetWork + ( i * strideWork );
						WORK[ wi ] += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				}
			} else {
				for ( i = 0; i < M; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
				}
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 );
					for ( i = 0; i < M && i <= j; i++ ) {
						wi = offsetWork + ( i * strideWork );
						WORK[ wi ] += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				}
			}
		} else {
			// Lower
			if ( udiag ) {
				for ( i = 0; i < mn; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 1.0;
				}
				for ( i = N; i < M; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
				}
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 ) + ( ( j + 1 ) * sa1 );
					for ( i = j + 1; i < M; i++ ) {
						wi = offsetWork + ( i * strideWork );
						WORK[ wi ] += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				}
			} else {
				for ( i = 0; i < M; i++ ) {
					WORK[ offsetWork + ( i * strideWork ) ] = 0.0;
				}
				for ( j = 0; j < N; j++ ) {
					ai = oA + ( j * sa2 ) + ( j * sa1 );
					for ( i = j; i < M; i++ ) {
						wi = offsetWork + ( i * strideWork );
						WORK[ wi ] += hypot( Av[ ai ], Av[ ai + 1 ] );
						ai += sa1;
					}
				}
			}
		}
		value = 0.0;
		for ( i = 0; i < M; i++ ) {
			temp = WORK[ offsetWork + ( i * strideWork ) ];
			if ( value < temp || temp !== temp ) {
				value = temp;
			}
		}
	} else if ( norm === 'frobenius' ) {
		// Frobenius norm using zlassq per column
		if ( uplo === 'upper' ) {
			if ( udiag ) {
				scale = 1.0;
				sum = mn; // min(M,N) unit diagonal elements, each with |1|^2 = 1
				for ( j = 1; j < N; j++ ) {
					// Column j: rows 0 to min(M, j) - 1 (above diagonal)
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( ( M < j ) ? M : j, A, strideA1, offsetA + ( j * strideA2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
			} else {
				scale = 0.0;
				sum = 1.0;
				for ( j = 0; j < N; j++ ) {
					// Column j: rows 0 to min(M, j+1) - 1
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( ( M < j + 1 ) ? M : ( j + 1 ), A, strideA1, offsetA + ( j * strideA2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
			}
		} else {
			// Lower
			if ( udiag ) {
				scale = 1.0;
				sum = mn;
				for ( j = 0; j < N; j++ ) {
					// Column j: rows j+1 to M-1 (below diagonal)
					if ( M - j - 1 > 0 ) {
						scaleOut[ 0 ] = scale;
						sumsq[ 0 ] = sum;
						zlassq( M - j - 1, A, strideA1, offsetA + ( ( ( j + 1 < M ) ? j + 1 : M ) * strideA1 ) + ( j * strideA2 ), scaleOut, sumsq );
						scale = scaleOut[ 0 ];
						sum = sumsq[ 0 ];
					}
				}
			} else {
				scale = 0.0;
				sum = 1.0;
				for ( j = 0; j < N; j++ ) {
					// Column j: rows j to M-1
					scaleOut[ 0 ] = scale;
					sumsq[ 0 ] = sum;
					zlassq( M - j, A, strideA1, offsetA + ( j * strideA1 ) + ( j * strideA2 ), scaleOut, sumsq );
					scale = scaleOut[ 0 ];
					sum = sumsq[ 0 ];
				}
			}
		}
		value = scale * Math.sqrt( sum );
	} else {
		value = 0.0;
	}

	return value;
}


// EXPORTS //

export default zlantr;
