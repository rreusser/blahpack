/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-depth */

// MAIN //

/**
* Performs the matrix-matrix operation C := α·op(A)·op(B) + β·C, updating only the upper or lower triangle of `C`.
*
* ## Notes
*
* -   Follows the reference loop structure (an unblocked, column-at-a-time
*     kernel); the triangle of `C` that `uplo` excludes is never read or
*     written.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper (`'upper'`) or lower (`'lower'`) triangle of `C` is updated
* @param {TransposeOperation} transa - specifies op(A): `'no-transpose'` or `'transpose'`
* @param {TransposeOperation} transb - specifies op(B): `'no-transpose'` or `'transpose'`
* @param {NonNegativeInteger} N - order of `C`, number of rows of op(A), and number of columns of op(B)
* @param {NonNegativeInteger} K - number of columns of op(A) and number of rows of op(B)
* @param {number} alpha - scalar multiplier for op(A)·op(B)
* @param {Float64Array} A - input matrix (`N`-by-`K` if `transa` is `'no-transpose'`, else `K`-by-`N`)
* @param {integer} strideA1 - stride of the first dimension of `A`
* @param {integer} strideA2 - stride of the second dimension of `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} B - input matrix (`K`-by-`N` if `transb` is `'no-transpose'`, else `N`-by-`K`)
* @param {integer} strideB1 - stride of the first dimension of `B`
* @param {integer} strideB2 - stride of the second dimension of `B`
* @param {NonNegativeInteger} offsetB - starting index for `B`
* @param {number} beta - scalar multiplier for `C`; when zero, `C` need not be set on input
* @param {Float64Array} C - `N`-by-`N` input/output matrix (only the `uplo` triangle is accessed)
* @param {integer} strideC1 - stride of the first dimension of `C`
* @param {integer} strideC2 - stride of the second dimension of `C`
* @param {NonNegativeInteger} offsetC - starting index for `C`
* @returns {Float64Array} `C`
*
* @example
* var A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
* var B = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
* var C = new Float64Array( [ 0.0, 99.0, 0.0, 0.0 ] );
*
* dgemmtr( 'upper', 'no-transpose', 'no-transpose', 2, 2, 1.0, A, 1, 2, 0, B, 1, 2, 0, 0.0, C, 1, 2, 0 );
* // C => <Float64Array>[ 23.0, 99.0, 31.0, 46.0 ]
*/
function dgemmtr( uplo, transa, transb, N, K, alpha, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, beta, C, strideC1, strideC2, offsetC ) {
	let istart, istop, temp, ic, i, j, l;

	const nota = ( transa === 'no-transpose' );
	const notb = ( transb === 'no-transpose' );
	const upper = ( uplo === 'upper' );

	if ( N === 0 ) {
		return C;
	}

	// And when alpha === zero...
	if ( alpha === 0.0 ) {
		if ( beta === 0.0 ) {
			for ( j = 0; j < N; j++ ) {
				if ( upper ) {
					istart = 0;
					istop = j;
				} else {
					istart = j;
					istop = N - 1;
				}
				for ( i = istart; i <= istop; i++ ) {
					C[ offsetC + ( i * strideC1 ) + ( j * strideC2 ) ] = 0.0;
				}
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				if ( upper ) {
					istart = 0;
					istop = j;
				} else {
					istart = j;
					istop = N - 1;
				}
				for ( i = istart; i <= istop; i++ ) {
					ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
					C[ ic ] = beta * C[ ic ];
				}
			}
		}
		return C;
	}

	// Start the operations...
	if ( notb ) {
		if ( nota ) {
			// Form C := alpha*A*B + beta*C...
			for ( j = 0; j < N; j++ ) {
				if ( upper ) {
					istart = 0;
					istop = j;
				} else {
					istart = j;
					istop = N - 1;
				}
				if ( beta === 0.0 ) {
					for ( i = istart; i <= istop; i++ ) {
						C[ offsetC + ( i * strideC1 ) + ( j * strideC2 ) ] = 0.0;
					}
				} else if ( beta !== 1.0 ) {
					for ( i = istart; i <= istop; i++ ) {
						ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
						C[ ic ] = beta * C[ ic ];
					}
				}
				for ( l = 0; l < K; l++ ) {
					temp = alpha * B[ offsetB + ( l * strideB1 ) + ( j * strideB2 ) ];
					for ( i = istart; i <= istop; i++ ) {
						ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
						C[ ic ] += temp * A[ offsetA + ( i * strideA1 ) + ( l * strideA2 ) ];
					}
				}
			}
		} else {
			// Form C := alpha*A**T*B + beta*C...
			for ( j = 0; j < N; j++ ) {
				if ( upper ) {
					istart = 0;
					istop = j;
				} else {
					istart = j;
					istop = N - 1;
				}
				for ( i = istart; i <= istop; i++ ) {
					temp = 0.0;
					for ( l = 0; l < K; l++ ) {
						temp += A[ offsetA + ( l * strideA1 ) + ( i * strideA2 ) ] * B[ offsetB + ( l * strideB1 ) + ( j * strideB2 ) ];
					}
					ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
					if ( beta === 0.0 ) {
						C[ ic ] = alpha * temp;
					} else {
						C[ ic ] = ( alpha * temp ) + ( beta * C[ ic ] );
					}
				}
			}
		}
	} else if ( nota ) {
		// Form C := alpha*A*B**T + beta*C...
		for ( j = 0; j < N; j++ ) {
			if ( upper ) {
				istart = 0;
				istop = j;
			} else {
				istart = j;
				istop = N - 1;
			}
			if ( beta === 0.0 ) {
				for ( i = istart; i <= istop; i++ ) {
					C[ offsetC + ( i * strideC1 ) + ( j * strideC2 ) ] = 0.0;
				}
			} else if ( beta !== 1.0 ) {
				for ( i = istart; i <= istop; i++ ) {
					ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
					C[ ic ] = beta * C[ ic ];
				}
			}
			for ( l = 0; l < K; l++ ) {
				temp = alpha * B[ offsetB + ( j * strideB1 ) + ( l * strideB2 ) ];
				for ( i = istart; i <= istop; i++ ) {
					ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
					C[ ic ] += temp * A[ offsetA + ( i * strideA1 ) + ( l * strideA2 ) ];
				}
			}
		}
	} else {
		// Form C := alpha*A**T*B**T + beta*C...
		for ( j = 0; j < N; j++ ) {
			if ( upper ) {
				istart = 0;
				istop = j;
			} else {
				istart = j;
				istop = N - 1;
			}
			for ( i = istart; i <= istop; i++ ) {
				temp = 0.0;
				for ( l = 0; l < K; l++ ) {
					temp += A[ offsetA + ( l * strideA1 ) + ( i * strideA2 ) ] * B[ offsetB + ( j * strideB1 ) + ( l * strideB2 ) ];
				}
				ic = offsetC + ( i * strideC1 ) + ( j * strideC2 );
				if ( beta === 0.0 ) {
					C[ ic ] = alpha * temp;
				} else {
					C[ ic ] = ( alpha * temp ) + ( beta * C[ ic ] );
				}
			}
		}
	}
	return C;
}


// EXPORTS //

export default dgemmtr;
