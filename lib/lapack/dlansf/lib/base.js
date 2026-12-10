/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-lines, max-lines-per-function, max-statements, max-depth, max-params, no-lonely-if */

// MODULES //

import dlassq from '../../dlassq/lib/base.js';


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );
const SCALE_FROBENIUS_TRANSPOSE = new Float64Array( 1 );
const SUMSQ_FROBENIUS_TRANSPOSE = new Float64Array( 1 );


// MAIN //

/**
* Returns the value of the one-norm, Frobenius norm, infinity-norm, or the largest absolute value of any element of a real symmetric matrix stored in Rectangular Full Packed (RFP) format.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {('no-transpose'|'transpose')} transr - `'no-transpose'` or `'transpose'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} A - RFP array of length N*(N+1)/2
* @param {integer} strideA - stride for `A`
* @param {NonNegativeInteger} offsetA - starting index for `A`
* @param {Float64Array} WORK - workspace of length N (only for `'one-norm'`/`'inf-norm'` norms)
* @param {integer} strideWork - stride of WORK
* @param {NonNegativeInteger} offsetWork - starting index of WORK
* @returns {number} the norm value
*/
function dlansf( norm, transr, uplo, N, A, strideA, offsetA, WORK, strideWork, offsetWork ) {
	/** @type {number} */
	let ifm;
	/** @type {number} */
	let ilu;
	/** @type {number} */
	let noe;
	/** @type {number} */
	let lda;
	/** @type {number} */
	let sa;

	if ( N === 0 ) {
		return 0.0;
	}
	if ( N === 1 ) {
		return Math.abs( A[ offsetA ] );
	}

	sa = strideA;

	// Set noe = 1 if n is odd, 0 if even
	noe = ( N % 2 === 0 ) ? 0 : 1;

	// Set ifm = 1 when transr='no-transpose', 0 when 'transpose'
	ifm = ( transr === 'transpose' ) ? 0 : 1;

	// Set ilu = 0 when uplo='upper', 1 when 'lower'
	ilu = ( uplo === 'upper' ) ? 0 : 1;

	// Compute LDA (leading dimension of the RFP rectangle)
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
		let nrows, ncols, val, tmp, ii, jj;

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
				tmp = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
		let val, tmp, kk, ab, ss, ii, jj, ll;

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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ( jj + kk ) * strideWork ) ] = ss + ab;
					if ( ii === kk + kk ) {
						break; // eslint-disable-line no-restricted-syntax
					}
					ii += 1;
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( jj * strideWork ) ] += ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < kk; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					}
					if ( jj > 0 ) {
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ss;
						ii += 1;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( jj * strideWork ) ] = ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ( jj + kk ) * strideWork ) ] = ss + ab;
					ii += 1;
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( jj * strideWork ) ] += ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < kk; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss += ab;
					WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ss;
					ii += 1;
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( jj * strideWork ) ] = ab;
					ss = 0.0;
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
		let val, tmp, n1k, kk, ab, ss, ii, jj, ll;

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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ( ii + n1k ) * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] = ss;
				}
				// Jj = n1k = kk - 1 is special
				ss = Math.abs( A[ offsetA + ( ( 0 + ( jj * lda ) ) * sa ) ] );
				for ( ii = 1; ii < kk; ii++ ) {
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ( ii + n1k ) * strideWork ) ] += ab;
					ss += ab;
				}
				WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				for ( jj = kk; jj < N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - kk - 1; ii++ ) {
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss += ab;
					WORK[ offsetWork + ( ( jj - kk ) * strideWork ) ] += ss;
					ii += 1;
					ss = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss += ab;
					WORK[ offsetWork + ( jj * strideWork ) ] = ss;
					ii += 1;
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss = ab;
					for ( ll = kk + jj + 1; ll < N; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( ( kk + jj ) * strideWork ) ] += ss;
				}
				// Jj = kk - 1 is special
				ss = 0.0;
				for ( ii = 0; ii <= kk - 2; ii++ ) {
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					ss += ab;
				}
				ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
				ss += ab;
				WORK[ offsetWork + ( ii * strideWork ) ] = ss;
				for ( jj = kk; jj < N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk; ii++ ) {
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] = ss;
				}
				// Jj = kk
				ab = Math.abs( A[ offsetA + ( ( 0 + ( jj * lda ) ) * sa ) ] );
				ss = ab;
				for ( ii = 1; ii < kk; ii++ ) {
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					ss += ab;
				}
				WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				for ( jj = kk + 1; jj < N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - 2 - kk; ii++ ) {
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss += ab;
					WORK[ offsetWork + ( ( jj - kk - 1 ) * strideWork ) ] += ss;
					ii += 1;
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss = ab;
					for ( ll = jj + 1; ll < N; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
						ss += ab;
					}
					WORK[ offsetWork + ( jj * strideWork ) ] += ss;
				}
				// Jj = N
				ss = 0.0;
				for ( ii = 0; ii <= kk - 2; ii++ ) {
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					ss += ab;
				}
				ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
				// Jj = 0 is special
				ss = Math.abs( A[ offsetA + ( ( 0 + ( 0 * lda ) ) * sa ) ] );
				for ( ii = 1; ii < kk; ii++ ) {
					ab = Math.abs( A[ offsetA + ( ( ii + ( 0 * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ( ii + kk ) * strideWork ) ] += ab;
					ss += ab;
				}
				WORK[ offsetWork + ( kk * strideWork ) ] += ss;
				for ( jj = 1; jj < kk; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii <= jj - 2; ii++ ) {
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						WORK[ offsetWork + ( ii * strideWork ) ] += ab;
						ss += ab;
					}
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss += ab;
					WORK[ offsetWork + ( ( jj - 1 ) * strideWork ) ] = ss;
					ii += 1;
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					ss = ab;
					for ( ll = kk + jj + 1; ll < N; ll++ ) {
						ii += 1;
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
						ss += ab;
						WORK[ offsetWork + ( ll * strideWork ) ] += ab;
					}
					WORK[ offsetWork + ( ( kk + jj ) * strideWork ) ] += ss;
				}
				// Jj = kk is special
				ss = 0.0;
				for ( ii = 0; ii <= kk - 2; ii++ ) {
					ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
					WORK[ offsetWork + ( ii * strideWork ) ] += ab;
					ss += ab;
				}
				ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
				ss += ab;
				WORK[ offsetWork + ( ii * strideWork ) ] = ss;
				for ( jj = kk + 1; jj <= N; jj++ ) {
					ss = 0.0;
					for ( ii = 0; ii < kk; ii++ ) {
						ab = Math.abs( A[ offsetA + ( ( ii + ( jj * lda ) ) * sa ) ] );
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
				// Upper
				for ( jj = 0; jj <= kk - 3; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk - jj - 2, A, sa, offsetA + ( ( kk + jj + 1 + ( jj * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk + jj - 1, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk - 1, A, ( lda + 1 ) * sa, offsetA + ( kk * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( ( kk - 1 ) * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( N - jj - 1, A, sa, offsetA + ( ( jj + 1 + ( jj * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( jj, A, sa, offsetA + ( ( ( 1 + jj ) * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk - 1, A, ( lda + 1 ) * sa, offsetA + ( lda * sa ), scale, sumsq );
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
					dlassq( kk - jj - 1, A, sa, offsetA + ( ( kk + jj + 2 + ( jj * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk + jj, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( ( kk + 1 ) * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( kk * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( N - jj - 1, A, sa, offsetA + ( ( jj + 2 + ( jj * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( jj, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + sa, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA, scale, sumsq );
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
					dlassq( jj, A, sa, offsetA + ( ( ( kk + jj ) * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk - jj - 1, A, sa, offsetA + ( ( jj + 1 + ( ( jj + kk - 1 ) * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk - 1, A, ( lda + 1 ) * sa, offsetA + ( ( kk * lda ) * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( ( ( kk - 1 ) * lda ) * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( jj, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = kk; jj < N; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 3; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk - jj - 2, A, sa, offsetA + ( ( jj + 2 + ( jj * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk - 1, A, ( lda + 1 ) * sa, offsetA + sa, scale, sumsq );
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
					dlassq( jj, A, sa, offsetA + ( ( ( kk + 1 + jj ) * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk - jj - 1, A, sa, offsetA + ( ( jj + 1 + ( ( jj + kk ) * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( ( ( kk + 1 ) * lda ) * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( ( kk * lda ) * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			} else {
				// Lower
				for ( jj = 1; jj < kk; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( jj, A, sa, offsetA + ( ( ( jj + 1 ) * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = kk + 1; jj <= N; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk, A, sa, offsetA + ( ( jj * lda ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				for ( jj = 0; jj <= kk - 2; jj++ ) {
					scale[ 0 ] = scl;
					sumsq[ 0 ] = ssq;
					dlassq( kk - jj - 1, A, sa, offsetA + ( ( jj + 1 + ( jj * lda ) ) * sa ), scale, sumsq );
					scl = scale[ 0 ];
					ssq = sumsq[ 0 ];
				}
				ssq += ssq;
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA + ( lda * sa ), scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
				scale[ 0 ] = scl;
				sumsq[ 0 ] = ssq;
				dlassq( kk, A, ( lda + 1 ) * sa, offsetA, scale, sumsq );
				scl = scale[ 0 ];
				ssq = sumsq[ 0 ];
			}
		}
		return scl * Math.sqrt( ssq );
	}
}


// EXPORTS //

export default dlansf;
