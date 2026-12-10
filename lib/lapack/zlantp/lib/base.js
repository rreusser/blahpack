/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-lines-per-function, max-statements */

// MODULES //

import { reinterpret, hypot } from '../../../util.js';
import zlassq from '../../zlassq/lib/base.js';


// FUNCTIONS //

/**
* Computes the max-norm of a complex triangular matrix in packed storage.
*
* @private
* @param {Float64Array} APv - Float64 view of packed matrix
* @param {integer} sap - stride in Float64 elements
* @param {integer} oA - offset in Float64 elements
* @param {boolean} udiag - whether the matrix has unit diagonal
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @returns {number} max-norm value
*/
function maxNorm( APv, sap, oA, udiag, uplo, N ) {
	let value, temp, k, i, j;

	k = oA;
	value = ( udiag ) ? 1.0 : 0.0;
	if ( uplo === 'upper' ) {
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < j; i++ ) {
				temp = hypot( APv[ k ], APv[ k + 1 ] );
				if ( value < temp || temp !== temp ) {
					value = temp;
				}
				k += sap;
			}
			if ( udiag ) {
				k += sap; // skip diagonal
			} else {
				temp = hypot( APv[ k ], APv[ k + 1 ] );
				if ( value < temp || temp !== temp ) {
					value = temp;
				}
				k += sap;
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			if ( udiag ) {
				k += sap; // skip diagonal
			} else {
				temp = hypot( APv[ k ], APv[ k + 1 ] );
				if ( value < temp || temp !== temp ) {
					value = temp;
				}
				k += sap;
			}
			for ( i = j + 1; i < N; i++ ) {
				temp = hypot( APv[ k ], APv[ k + 1 ] );
				if ( value < temp || temp !== temp ) {
					value = temp;
				}
				k += sap;
			}
		}
	}
	return value;
}

/**
* Computes the one-norm of a complex triangular matrix in packed storage.
*
* @private
* @param {Float64Array} APv - Float64 view of packed matrix
* @param {integer} sap - stride in Float64 elements
* @param {integer} oA - offset in Float64 elements
* @param {boolean} udiag - whether the matrix has unit diagonal
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @returns {number} one-norm value
*/
function oneNorm( APv, sap, oA, udiag, uplo, N ) {
	let value, sum, k, i, j;

	value = 0.0;
	k = oA;
	if ( uplo === 'upper' ) {
		for ( j = 0; j < N; j++ ) {
			sum = ( udiag ) ? 1.0 : 0.0;
			for ( i = 0; i < j; i++ ) {
				sum += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
			if ( udiag ) {
				k += sap; // skip diagonal
			} else {
				sum += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
			if ( value < sum || sum !== sum ) {
				value = sum;
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			sum = ( udiag ) ? 1.0 : 0.0;
			if ( udiag ) {
				k += sap; // skip diagonal
			} else {
				sum += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
			for ( i = j + 1; i < N; i++ ) {
				sum += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
			if ( value < sum || sum !== sum ) {
				value = sum;
			}
		}
	}
	return value;
}

/**
* Computes the infinity-norm of a complex triangular matrix in packed storage.
*
* @private
* @param {Float64Array} APv - Float64 view of packed matrix
* @param {integer} sap - stride in Float64 elements
* @param {integer} oA - offset in Float64 elements
* @param {boolean} udiag - whether the matrix has unit diagonal
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} WORK - workspace array
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} infinity-norm value
*/
function infNorm( APv, sap, oA, udiag, uplo, N, WORK, strideWork, offsetWork ) {
	let value, temp, wi, k, i, j;

	for ( i = 0; i < N; i++ ) {
		WORK[ offsetWork + ( i * strideWork ) ] = ( udiag ) ? 1.0 : 0.0;
	}
	k = oA;
	if ( uplo === 'upper' ) {
		for ( j = 0; j < N; j++ ) {
			for ( i = 0; i < j; i++ ) {
				wi = offsetWork + ( i * strideWork );
				WORK[ wi ] += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
			if ( udiag ) {
				k += sap; // skip diagonal
			} else {
				wi = offsetWork + ( j * strideWork );
				WORK[ wi ] += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
		}
	} else {
		for ( j = 0; j < N; j++ ) {
			if ( udiag ) {
				k += sap; // skip diagonal
			} else {
				wi = offsetWork + ( j * strideWork );
				WORK[ wi ] += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
			for ( i = j + 1; i < N; i++ ) {
				wi = offsetWork + ( i * strideWork );
				WORK[ wi ] += hypot( APv[ k ], APv[ k + 1 ] );
				k += sap;
			}
		}
	}
	value = 0.0;
	for ( i = 0; i < N; i++ ) {
		temp = WORK[ offsetWork + ( i * strideWork ) ];
		if ( value < temp || temp !== temp ) {
			value = temp;
		}
	}
	return value;
}

/**
* Computes the Frobenius norm of a complex triangular matrix in packed storage.
*
* @private
* @param {Complex128Array} AP - packed triangular matrix
* @param {integer} strideAP - stride for AP (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for AP (in complex elements)
* @param {boolean} udiag - whether the matrix has unit diagonal
* @param {string} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix
* @returns {number} Frobenius norm value
*/
function frobNorm( AP, strideAP, offsetAP, udiag, uplo, N ) {
	const scaleOut = SCALE_OUT;
	const sumsq = SUMSQ;
	let scale, sum, k, j;

	if ( uplo === 'upper' ) {
		if ( udiag ) {
			scale = 1.0;
			sum = N;
			k = offsetAP + 1; // skip first diagonal
			for ( j = 1; j < N; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				zlassq( j, AP, strideAP, k, scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
				k += j + 1;
			}
		} else {
			scale = 0.0;
			sum = 1.0;
			k = offsetAP;
			for ( j = 0; j < N; j++ ) {
				scaleOut[ 0 ] = scale;
				sumsq[ 0 ] = sum;
				zlassq( j + 1, AP, strideAP, k, scaleOut, sumsq );
				scale = scaleOut[ 0 ];
				sum = sumsq[ 0 ];
				k += j + 1;
			}
		}
	} else if ( udiag ) {
		scale = 1.0;
		sum = N;
		k = offsetAP + 1; // skip first diagonal
		for ( j = 0; j < N - 1; j++ ) {
			scaleOut[ 0 ] = scale;
			sumsq[ 0 ] = sum;
			zlassq( N - j - 1, AP, strideAP, k, scaleOut, sumsq );
			scale = scaleOut[ 0 ];
			sum = sumsq[ 0 ];
			k += N - j;
		}
	} else {
		scale = 0.0;
		sum = 1.0;
		k = offsetAP;
		for ( j = 0; j < N; j++ ) {
			scaleOut[ 0 ] = scale;
			sumsq[ 0 ] = sum;
			zlassq( N - j, AP, strideAP, k, scaleOut, sumsq );
			scale = scaleOut[ 0 ];
			sum = sumsq[ 0 ];
			k += N - j;
		}
	}
	return scale * Math.sqrt( sum );
}


// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE_OUT = new Float64Array( 1 );
const SUMSQ = new Float64Array( 1 );


// MAIN //

/**
* Returns the value of the one-norm, Frobenius norm, infinity-norm, or the element of largest absolute value of a complex triangular matrix supplied in packed form.
*
* @private
* @param {('one-norm'|'max'|'inf-norm'|'frobenius')} norm - norm type: `'max'`, `'one-norm'`, `'inf-norm'`, or `'frobenius'`
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {DiagonalType} diag - `'unit'` or `'non-unit'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} AP - packed triangular matrix
* @param {integer} strideAP - stride for AP (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for AP (in complex elements)
* @param {Float64Array} WORK - workspace array (length >= N when norm is `'inf-norm'`)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {number} norm value
*/
function zlantp( norm, uplo, diag, N, AP, strideAP, offsetAP, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len

	if ( N === 0 ) {
		return 0.0;
	}

	const APv = reinterpret( AP, 0 );
	const sap = strideAP * 2;
	const oA = offsetAP * 2;
	const udiag = ( diag === 'unit' );

	if ( norm === 'max' ) {
		return maxNorm( APv, sap, oA, udiag, uplo, N );
	}
	if ( norm === 'one-norm' ) {
		return oneNorm( APv, sap, oA, udiag, uplo, N );
	}
	if ( norm === 'inf-norm' ) {
		return infNorm( APv, sap, oA, udiag, uplo, N, WORK, strideWork, offsetWork );
	}
	if ( norm === 'frobenius' ) {
		return frobNorm( AP, strideAP, offsetAP, udiag, uplo, N );
	}
	return 0.0;
}


// EXPORTS //

export default zlantp;
