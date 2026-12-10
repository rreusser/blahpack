/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines-per-function, max-statements, max-depth, max-params, no-lonely-if */

// MODULES //

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const SCALE_FROBENIUS_TRANSPOSE = new Float64Array( 1 );
const SUMSQ_FROBENIUS_TRANSPOSE = new Float64Array( 1 );


// MAIN //

/**
* Returns the value of the one-norm, Frobenius norm, infinity-norm, or the
* largest absolute value of any element of a complex symmetric matrix stored
* in Rectangular Full Packed (RFP) format.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {('no-transpose'|'conjugate-transpose')} transr - `'no-transpose'` or `'conjugate-transpose'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {integer} N - order of the matrix
* @param {Complex128Array} A - RFP array of length N*(N+1)/2
* @param {integer} strideA - stride for `A` (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for `A` (in complex elements)
* @param {Float64Array} WORK - workspace of length N (only for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - starting index of WORK
* @returns {number} the norm value
*/
function zlansf( norm, transr, uplo, N, A, strideA, offsetA, WORK, strideWork, offsetWork ) {
	/** @type {number} */
	let ifm;
	/** @type {number} */
	let ilu;
	/** @type {number} */
	let noe;
	/** @type {number} */
	let lda;
	/** @type {Float64Array} */
	let Av;
	/** @type {number} */
	let oA;
	/** @type {number} */
	let sa;

	if ( N === 0 ) {
		return 0.0;
	}
	if ( N === 1 ) {
		Av = reinterpret( A, 0 );
		oA = offsetA * 2;
		return hypot( Av[ oA ], Av[ oA + 1 ] );
	}

	sa = strideA;
	Av = reinterpret( A, 0 );
	oA = offsetA * 2;

	// Set noe = 1 if n is odd, 0 if even
	noe = ( N % 2 === 0 ) ? 0 : 1;

	// Set ifm = 1 when transr='no-transpose', 0 when 'conjugate-transpose'
	ifm = ( transr === 'conjugate-transpose' ) ? 0 : 1;

	// Set ilu = 0 when uplo='upper', 1 when 'lower'
	ilu = ( uplo === 'upper' ) ? 0 : 1;

	// Compute LDA (leading dimension of the RFP rectangle, in complex elements)
	if ( ifm === 1 ) {
		if ( noe === 1 ) {
			lda = N;
		} else {
			lda = N + 1;
		}
	} else {
		lda = Math.floor( ( N + 1 ) / 2 );
	}

	if ( norm === 'max' ) {
		return maxNorm();
	}
	if ( norm === 'one-norm' || norm === 'inf-norm' ) {
		return oneNorm();
	}
	if ( norm === 'frobenius' ) {
		return frobeniusNorm();
	}
	return 0.0;


	/**
	* Computes the max absolute value norm.
	*
	* @private
	* @returns {number} max norm
	*/
	function maxNorm() {
		let nrows, ncols, val, tmp, ii, jj, ip;

		const kk = Math.floor( ( N + 1 ) / 2 );
		val = 0.0;

		if ( noe === 1 ) {
			nrows = ( ifm === 1 ) ? N : kk;
			ncols = ( ifm === 1 ) ? kk : N;
		} else {
			nrows = ( ifm === 1 ) ? ( N + 1 ) : kk;
			ncols = ( ifm === 1 ) ? kk : ( N + 1 );
		}

		for ( jj = 0; jj < ncols; jj++ ) {
			for ( ii = 0; ii < nrows; ii++ ) {
				ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
				tmp = hypot( Av[ ip ], Av[ ip + 1 ] );
				if ( val < tmp || tmp !== tmp ) {
					val = tmp;
				}
			}
		}
		return val;
	}

	/**
	* Dispatches one-norm computation.
	*
	* @private
	* @returns {number} one norm
	*/
	function oneNorm() {
		if ( ifm === 1 ) {
			return oneNormNormal();
		}
		return oneNormTranspose();
	}

	/**
	* Dispatches Frobenius norm computation.
	*
	* @private
	* @returns {number} Frobenius norm
	*/
	function frobeniusNorm() {
		if ( ifm === 1 ) {
			return frobeniusNormal();
		}
		return frobeniusTranspose();
	}

	/**
	* One-norm for normal (non-transposed) RFP layout.
	*
	* @private
	* @returns {number} norm value
	*/
	function oneNormNormal() {
		let val, tmp, kk, ab, ss, ii, jj, ll, ip;

		kk = Math.floor( N / 2 );

		if ( noe === 1 ) {
			// N is odd
			if ( ilu === 0 ) {
				// Upper
				for ( ii = 0; ii < kk; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = 0; jj <= kk; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk + jj; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ( jj + kk ) * strideWork ) ] = ss + ab;
					if ( ii === kk + kk ) {
						break; // eslint-disable-line no-restricted-syntax
					}
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( jj * strideWork ) ] += ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < kk; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			} else {
				// Lower (ilu=1)
				kk += 1;
				for ( ii = kk; ii < N; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = kk - 1; jj >= 0; jj-- ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - 2; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					}
					if ( jj > 0 ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ss;
						ii += 1;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( jj * strideWork ) ] = ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			}
		} else {
			// N is even
			if ( ilu === 0 ) {
				// Upper
				for ( ii = 0; ii < kk; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = 0; jj < kk; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk + jj; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ( jj + kk ) * strideWork ) ] = ss + ab;
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( jj * strideWork ) ] += ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < kk; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			} else {
				// Lower (ilu=1)
				for ( ii = kk; ii < N; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = kk - 1; jj >= 0; jj-- ) {
					ss = 0.0;
					for ( ii = 0; ii < jj; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss += ab;
					WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ss;
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( jj * strideWork ) ] = ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			}
		}
		return val;
	}

	/**
	* One-norm for transposed RFP layout.
	*
	* @private
	* @returns {number} norm value
	*/
	function oneNormTranspose() {
		let val, tmp, n1k, kk, ab, ss, ii, jj, ll, ip;

		kk = Math.floor( N / 2 );

		if ( noe === 1 ) {
			// N is odd
			if ( ilu === 0 ) {
				// Upper
				n1k = kk;
				kk += 1;
				for ( ii = n1k; ii < N; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = 0; jj < n1k; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ( ii + n1k ) * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] = ss;
				}
				// Jj = n1k = kk - 1 is special
				ip = oA + ( 2 * ( ( jj * lda ) * sa ) );
				ss = hypot( Av[ ip ], Av[ ip + 1 ] );
				for ( ii = 1; ii < kk; ii++ ) {
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ( ii + n1k ) * strideWork ) ] += ab;
					ss += ab;
				}
				WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				for ( jj = kk; jj < N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - kk - 1; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss += ab;
					WORK[ offsetWork + ( ( jj - kk ) * strideWork ) ] += ss;
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ss = hypot( Av[ ip ], Av[ ip + 1 ] );
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			} else {
				// Lower (ilu=1)
				kk += 1;
				for ( ii = kk; ii < N; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < jj; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss += ab;
					WORK[ offsetWork + ( jj * strideWork ) ] = ss;
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss = ab;
					for ( ll = kk + jj + 1; ll < N; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( ( kk + jj ) * strideWork ) ] += ss;
				}
				// Jj = kk - 1 is special
				ss = 0.0;
				for ( ii = 0; ii <= kk - 2; ii++ ) {
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					ss += ab;
				}
				ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
				ab = hypot( Av[ ip ], Av[ ip + 1 ] );
				ss += ab;
				WORK[ offsetWork + ( ii * strideWork ) ] = ss;
				for ( jj = kk; jj < N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			}
		} else {
			// N is even
			if ( ilu === 0 ) {
				// Upper
				for ( ii = kk; ii < N; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				for ( jj = 0; jj < kk; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] = ss;
				}
				// Jj = kk
				ip = oA + ( 2 * ( ( jj * lda ) * sa ) );
				ab = hypot( Av[ ip ], Av[ ip + 1 ] );
				ss = ab;
				for ( ii = 1; ii < kk; ii++ ) {
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					ss += ab;
				}
				WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				for ( jj = kk + 1; jj < N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - 2 - kk; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss += ab;
					WORK[ offsetWork + ( ( jj - kk - 1 ) * strideWork ) ] += ss;
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss = ab;
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				// Jj = n
				ss = 0.0;
				for ( ii = 0; ii <= kk - 2; ii++ ) {
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					ss += ab;
				}
				ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
				ab = hypot( Av[ ip ], Av[ ip + 1 ] );
				ss += ab;
				WORK[ offsetWork + ( ii * strideWork ) ] += ss;
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			} else {
				// Lower (ilu=1)
				for ( ii = kk; ii < N; ii++ ) {
					WORK[ offsetWork + ( ii * strideWork ) ] = 0.0;
				}
				// jj=0 is special
				ip = oA;
				ss = hypot( Av[ ip ], Av[ ip + 1 ] );
				for ( ii = 1; ii < kk; ii++ ) {
					ip = oA + ( 2 * ( ii * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					ss += ab;
				}
				WORK[ offsetWork + ( kk * strideWork ) ] += ss;
				for ( jj = 1; jj < kk; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - 2; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss += ab;
					WORK[ offsetWork + ( ( jj - 1 ) * strideWork ) ] = ss;
					ii += 1;
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					ss = ab;
					for ( ll = kk + jj + 1; ll < N; ll++ ) {
						ii += 1;
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( ( kk + jj ) * strideWork ) ] += ss;
				}
				// Jj = kk is special
				ss = 0.0;
				for ( ii = 0; ii <= kk - 2; ii++ ) {
					ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
					ab = hypot( Av[ ip ], Av[ ip + 1 ] );
					WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					ss += ab;
				}
				ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
				ab = hypot( Av[ ip ], Av[ ip + 1 ] );
				ss += ab;
				WORK[ offsetWork + ( ii * strideWork ) ] = ss;
				for ( jj = kk + 1; jj <= N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk; ii++ ) {
						ip = oA + ( 2 * ( ( ii + ( jj * lda ) ) * sa ) );
						ab = hypot( Av[ ip ], Av[ ip + 1 ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( ( jj - 1 ) * strideWork ) ] += ss;
				}
				val = WORK[ offsetWork ];
				for ( ii = 1; ii < N; ii++ ) {
					tmp = WORK[ offsetWork + ( ii * strideWork ) ];
					if ( val < tmp || tmp !== tmp ) {
						val = tmp;
					}
				}
			}
		}
		return val;
	}

	/**
	* Frobenius norm for normal RFP layout.
	*
	* @private
	* @returns {number} Frobenius norm
	*/
	function frobeniusNormal() {
		const scale = SCALE;
		const sumsq = SUMSQ;
		let scl, ssq, jj;

		const kk = Math.floor( ( N + 1 ) / 2 );
		scl = 0.0;
		ssq = 1.0;

		if ( noe === 1 ) {
			if ( ilu === 0 ) {
				// A is upper
				for ( jj = 0; jj <= kk - 3; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk - jj - 2, A, sa, offsetA + ((kk + jj + 1 + (jj * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk + jj - 1, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk - 1, A, (lda + 1) * sa, offsetA + (kk * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + ((kk - 1) * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( N - jj - 1, A, sa, offsetA + ((jj + 1 + (jj * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( jj, A, sa, offsetA + (((1 + jj) * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk - 1, A, (lda + 1) * sa, offsetA + (lda * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			}
		} else {
			// N is even
			if ( ilu === 0 ) {
				// Upper
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk - jj - 1, A, sa, offsetA + ((kk + jj + 2 + (jj * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk + jj, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + ((kk + 1) * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + (kk * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( N - jj - 1, A, sa, offsetA + ((jj + 2 + (jj * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( jj, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + sa, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			}
		}
		return scl * Math.sqrt( ssq );
	}

	/**
	* Frobenius norm for transposed RFP layout.
	*
	* @private
	* @returns {number} Frobenius norm
	*/
	function frobeniusTranspose() {
		const scale = SCALE_FROBENIUS_TRANSPOSE;
		const sumsq = SUMSQ_FROBENIUS_TRANSPOSE;
		let scl, ssq, jj;

		const kk = Math.floor( ( N + 1 ) / 2 );
		scl = 0.0;
		ssq = 1.0;

		if ( noe === 1 ) {
			if ( ilu === 0 ) {
				// Upper
				for ( jj = 1; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( jj, A, sa, offsetA + (((kk + jj) * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk - jj - 1, A, sa, offsetA + ((jj + 1 + ((jj + kk - 1) * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk - 1, A, (lda + 1) * sa, offsetA + ((kk * lda) * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + (((kk - 1) * lda) * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( jj, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = kk; jj < N; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 3; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk - jj - 2, A, sa, offsetA + ((jj + 2 + (jj * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk - 1, A, (lda + 1) * sa, offsetA + sa, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			}
		} else {
			// N is even
			if ( ilu === 0 ) {
				// Upper
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( jj, A, sa, offsetA + (((kk + 1 + jj) * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk - jj - 1, A, sa, offsetA + ((jj + 1 + ((jj + kk) * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + (((kk + 1) * lda) * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + ((kk * lda) * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( jj, A, sa, offsetA + (((jj + 1) * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = kk + 1; jj <= N; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk, A, sa, offsetA + ((jj * lda) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					zlassq( kk - jj - 1, A, sa, offsetA + ((jj + 1 + (jj * lda)) * sa), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA + (lda * sa), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				zlassq( kk, A, (lda + 1) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			}
		}
		return scl * Math.sqrt( ssq );
	}
}


// EXPORTS //

export default zlansf;
