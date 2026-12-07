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


// MAIN //

/**
* Applies a sequence of real plane rotations to a complex general matrix.
*
* When SIDE = 'L', the transformation takes the form:
* `A := P*A`
* When SIDE = 'R', the transformation takes the form:
* A := A*P^T
*
* where P is an orthogonal matrix consisting of a sequence of z plane
* rotations, with z = M-1 when SIDE = 'L' and z = N-1 when SIDE = 'R',
* and P^T is the transpose of P.
*
* C and S are real arrays with simple stride/offset.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {('variable'|'top'|'bottom')} pivot - `'variable'`, `'top'`, or `'bottom'`
* @param {('forward'|'backward')} direct - `'forward'` or `'backward'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {Float64Array} c - array of cosines (real)
* @param {integer} strideC - stride for `c`
* @param {NonNegativeInteger} offsetC - starting index for `c`
* @param {Float64Array} s - array of sines (real)
* @param {integer} strideS - stride for `s`
* @param {NonNegativeInteger} offsetS - starting index for `s`
* @param {Complex128Array} A - input/output matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @returns {Complex128Array} A
*/
function zlasr( side, pivot, direct, M, N, c, strideC, offsetC, s, strideS, offsetS, A, strideA1, strideA2, offsetA ) {
	let tempRe, tempIm, ctemp, stemp, idx1, idx2, aRe, aIm, i, j;

	if ( M === 0 || N === 0 ) {
		return A;
	}

	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;

	if ( side === 'left' ) {
		// Apply rotations from the left (act on rows)
		if ( pivot === 'variable' ) {
			if ( direct === 'forward' ) {
				// Variable pivot, forward direction
				for ( j = 0; j < M - 1; j++ ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < N; i++ ) {
							idx1 = oA + (( j + 1 ) * sa1) + (i * sa2);
							idx2 = oA + (j * sa1) + (i * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			} else {
				// Variable pivot, backward direction
				for ( j = M - 2; j >= 0; j-- ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < N; i++ ) {
							idx1 = oA + (( j + 1 ) * sa1) + (i * sa2);
							idx2 = oA + (j * sa1) + (i * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			}
		} else if ( pivot === 'top' ) {
			if ( direct === 'forward' ) {
				for ( j = 1; j < M; j++ ) {
					ctemp = c[ offsetC + (( j - 1 ) * strideC) ];
					stemp = s[ offsetS + (( j - 1 ) * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < N; i++ ) {
							idx1 = oA + (j * sa1) + (i * sa2);
							idx2 = oA + (i * sa2); // row 0
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			} else {
				for ( j = M - 1; j >= 1; j-- ) {
					ctemp = c[ offsetC + (( j - 1 ) * strideC) ];
					stemp = s[ offsetS + (( j - 1 ) * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < N; i++ ) {
							idx1 = oA + (j * sa1) + (i * sa2);
							idx2 = oA + (i * sa2); // row 0
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			}
		} else if ( pivot === 'bottom' ) {
			if ( direct === 'forward' ) {
				for ( j = 0; j < M - 1; j++ ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < N; i++ ) {
							idx1 = oA + (j * sa1) + (i * sa2);
							idx2 = oA + (( M - 1 ) * sa1) + (i * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( stemp, aRe, aIm ) + mixed.rmulRe( ctemp, tempRe, tempIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( stemp, aRe, aIm ) + mixed.rmulIm( ctemp, tempRe, tempIm );
							Av[ idx2 ] = mixed.rmulRe( ctemp, aRe, aIm ) - mixed.rmulRe( stemp, tempRe, tempIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( ctemp, aRe, aIm ) - mixed.rmulIm( stemp, tempRe, tempIm );
						}
					}
				}
			} else {
				for ( j = M - 2; j >= 0; j-- ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < N; i++ ) {
							idx1 = oA + (j * sa1) + (i * sa2);
							idx2 = oA + (( M - 1 ) * sa1) + (i * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( stemp, aRe, aIm ) + mixed.rmulRe( ctemp, tempRe, tempIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( stemp, aRe, aIm ) + mixed.rmulIm( ctemp, tempRe, tempIm );
							Av[ idx2 ] = mixed.rmulRe( ctemp, aRe, aIm ) - mixed.rmulRe( stemp, tempRe, tempIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( ctemp, aRe, aIm ) - mixed.rmulIm( stemp, tempRe, tempIm );
						}
					}
				}
			}
		}
	} else if ( side === 'right' ) {
		// Apply rotations from the right (act on columns)
		if ( pivot === 'variable' ) {
			if ( direct === 'forward' ) {
				for ( j = 0; j < N - 1; j++ ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							idx1 = oA + (i * sa1) + (( j + 1 ) * sa2);
							idx2 = oA + (i * sa1) + (j * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			} else {
				for ( j = N - 2; j >= 0; j-- ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							idx1 = oA + (i * sa1) + (( j + 1 ) * sa2);
							idx2 = oA + (i * sa1) + (j * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			}
		} else if ( pivot === 'top' ) {
			if ( direct === 'forward' ) {
				for ( j = 1; j < N; j++ ) {
					ctemp = c[ offsetC + (( j - 1 ) * strideC) ];
					stemp = s[ offsetS + (( j - 1 ) * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							idx1 = oA + (i * sa1) + (j * sa2);
							idx2 = oA + (i * sa1); // col 0
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			} else {
				for ( j = N - 1; j >= 1; j-- ) {
					ctemp = c[ offsetC + (( j - 1 ) * strideC) ];
					stemp = s[ offsetS + (( j - 1 ) * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							idx1 = oA + (i * sa1) + (j * sa2);
							idx2 = oA + (i * sa1); // col 0
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( ctemp, tempRe, tempIm ) - mixed.rmulRe( stemp, aRe, aIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( ctemp, tempRe, tempIm ) - mixed.rmulIm( stemp, aRe, aIm );
							Av[ idx2 ] = mixed.rmulRe( stemp, tempRe, tempIm ) + mixed.rmulRe( ctemp, aRe, aIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( stemp, tempRe, tempIm ) + mixed.rmulIm( ctemp, aRe, aIm );
						}
					}
				}
			}
		} else if ( pivot === 'bottom' ) {
			if ( direct === 'forward' ) {
				for ( j = 0; j < N - 1; j++ ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							idx1 = oA + (i * sa1) + (j * sa2);
							idx2 = oA + (i * sa1) + (( N - 1 ) * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( stemp, aRe, aIm ) + mixed.rmulRe( ctemp, tempRe, tempIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( stemp, aRe, aIm ) + mixed.rmulIm( ctemp, tempRe, tempIm );
							Av[ idx2 ] = mixed.rmulRe( ctemp, aRe, aIm ) - mixed.rmulRe( stemp, tempRe, tempIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( ctemp, aRe, aIm ) - mixed.rmulIm( stemp, tempRe, tempIm );
						}
					}
				}
			} else {
				for ( j = N - 2; j >= 0; j-- ) {
					ctemp = c[ offsetC + (j * strideC) ];
					stemp = s[ offsetS + (j * strideS) ];
					if ( ctemp !== 1.0 || stemp !== 0.0 ) {
						for ( i = 0; i < M; i++ ) {
							idx1 = oA + (i * sa1) + (j * sa2);
							idx2 = oA + (i * sa1) + (( N - 1 ) * sa2);
							tempRe = Av[ idx1 ];
							tempIm = Av[ idx1 + 1 ];
							aRe = Av[ idx2 ];
							aIm = Av[ idx2 + 1 ];
							Av[ idx1 ] = mixed.rmulRe( stemp, aRe, aIm ) + mixed.rmulRe( ctemp, tempRe, tempIm );
							Av[ idx1 + 1 ] = mixed.rmulIm( stemp, aRe, aIm ) + mixed.rmulIm( ctemp, tempRe, tempIm );
							Av[ idx2 ] = mixed.rmulRe( ctemp, aRe, aIm ) - mixed.rmulRe( stemp, tempRe, tempIm );
							Av[ idx2 + 1 ] = mixed.rmulIm( ctemp, aRe, aIm ) - mixed.rmulIm( stemp, tempRe, tempIm );
						}
					}
				}
			}
		}
	}
	return A;
}


// EXPORTS //

export default zlasr;
