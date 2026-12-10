/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var, max-lines */

// MODULES //

import { copysign, maxnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'epsilon' );
const SFMIN = dlamch( 'safe-minimum' );
const BIGNUM = 1.0 / SFMIN;


// MAIN //

/**
* Solves the system (T - λ·I)·x = y or (T - λ·I)ᵀ·x = y using
* the LU factorization computed by dlagtf.
*
* @private
* @param {integer} job - 1: solve (T-lambda*I)x=y, no perturbation;
*                        -1: same with perturbation; 2: solve transpose, no perturbation;
*                        -2: transpose with perturbation
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} a - diagonal of U from dlagtf, length N
* @param {integer} strideA - stride for a
* @param {NonNegativeInteger} offsetA - offset for a
* @param {Float64Array} b - first super-diagonal of U from dlagtf, length N-1
* @param {integer} strideB - stride for b
* @param {NonNegativeInteger} offsetB - offset for b
* @param {Float64Array} c - sub-diagonal of L from dlagtf, length N-1
* @param {integer} strideC - stride for c
* @param {NonNegativeInteger} offsetC - offset for c
* @param {Float64Array} d - second super-diagonal of U from dlagtf, length N-2
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - offset for d
* @param {Int32Array} IN - on entry, IN as returned from dlagtf, length N: for 0 <= k < N-1, IN[k] = 1 if rows k and k+1 were interchanged at step k, else 0; IN[N-1] (dlagtf's 0-based index of the first small diagonal element of U, or -1 if none) is not read
* @param {integer} strideIN - stride for IN
* @param {NonNegativeInteger} offsetIN - offset for IN
* @param {Float64Array} y - right-hand side (overwritten with solution), length N
* @param {integer} strideY - stride for y
* @param {NonNegativeInteger} offsetY - offset for y
* @param {Float64Array} tol - input/output (length-1 array): with JOB < 0, TOL should be the minimum perturbation to be made to very small diagonal elements of U
* @returns {integer} status code (0 = success)
*/
function dlagts( job, N, a, strideA, offsetA, b, strideB, offsetB, c, strideC, offsetC, d, strideD, offsetD, IN, strideIN, offsetIN, y, strideY, offsetY, tol ) { // eslint-disable-line max-len, max-params
	let absak, pert, temp, ak, k;

	if ( Math.abs( job ) > 2 || job === 0 ) {
		return -1;
	}
	if ( N < 0 ) {
		return -2;
	}
	if ( N === 0 ) {
		return 0;
	}

	// When job < 0, compute tol if not positive
	if ( job < 0 ) {
		if ( tol[ 0 ] <= 0.0 ) {
			tol[ 0 ] = Math.abs( a[ offsetA ] );
			if ( N > 1 ) {
				tol[ 0 ] = maxnum( maxnum( tol[ 0 ], Math.abs( a[ offsetA + strideA ] ) ), Math.abs( b[ offsetB ] ) );
			}
			for ( k = 2; k < N; k++ ) {
				tol[ 0 ] = maxnum( maxnum( maxnum( tol[ 0 ], Math.abs( a[ offsetA + k * strideA ] ) ), Math.abs( b[ offsetB + ( k - 1 ) * strideB ] ) ), Math.abs( d[ offsetD + ( k - 2 ) * strideD ] ) );
			}
			tol[ 0 ] *= EPS;
			if ( tol[ 0 ] === 0.0 ) {
				tol[ 0 ] = EPS;
			}
		}
	}

	if ( Math.abs( job ) === 1 ) {
		// Forward sweep: apply permutation and L
		for ( k = 1; k < N; k++ ) {
			if ( IN[ offsetIN + ( k - 1 ) * strideIN ] === 0 ) {
				y[ offsetY + k * strideY ] -= c[ offsetC + ( k - 1 ) * strideC ] * y[ offsetY + ( k - 1 ) * strideY ];
			} else {
				temp = y[ offsetY + ( k - 1 ) * strideY ];
				y[ offsetY + ( k - 1 ) * strideY ] = y[ offsetY + k * strideY ];
				y[ offsetY + k * strideY ] = temp - c[ offsetC + ( k - 1 ) * strideC ] * y[ offsetY + k * strideY ];
			}
		}

		if ( job === 1 ) {
			// Back substitution without perturbation
			for ( k = N - 1; k >= 0; k-- ) {
				if ( k <= N - 3 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + k * strideB ] * y[ offsetY + ( k + 1 ) * strideY ] - d[ offsetD + k * strideD ] * y[ offsetY + ( k + 2 ) * strideY ];
				} else if ( k === N - 2 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + k * strideB ] * y[ offsetY + ( k + 1 ) * strideY ];
				} else {
					temp = y[ offsetY + k * strideY ];
				}
				ak = a[ offsetA + k * strideA ];
				absak = Math.abs( ak );
				if ( absak < 1.0 ) {
					if ( absak < SFMIN ) {
						if ( absak === 0.0 || Math.abs( temp ) * SFMIN > absak ) {
							return k + 1; // 1-based
						}
						temp *= BIGNUM;
						ak *= BIGNUM;
					} else if ( Math.abs( temp ) > absak * BIGNUM ) {
						return k + 1; // 1-based
					}
				}
				y[ offsetY + k * strideY ] = temp / ak;
			}
		} else {
			// Back substitution with perturbation (job === -1)
			for ( k = N - 1; k >= 0; k-- ) {
				if ( k <= N - 3 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + k * strideB ] * y[ offsetY + ( k + 1 ) * strideY ] - d[ offsetD + k * strideD ] * y[ offsetY + ( k + 2 ) * strideY ];
				} else if ( k === N - 2 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + k * strideB ] * y[ offsetY + ( k + 1 ) * strideY ];
				} else {
					temp = y[ offsetY + k * strideY ];
				}
				ak = a[ offsetA + k * strideA ];
				pert = copysign( tol[ 0 ], ak );
				while ( true ) { // eslint-disable-line no-constant-condition
					absak = Math.abs( ak );
					if ( absak < 1.0 ) {
						if ( absak < SFMIN ) {
							if ( absak === 0.0 || Math.abs( temp ) * SFMIN > absak ) {
								ak += pert;
								pert *= 2.0;
								continue;
							}
							temp *= BIGNUM;
							ak *= BIGNUM;
						} else if ( Math.abs( temp ) > absak * BIGNUM ) {
							ak += pert;
							pert *= 2.0;
							continue;
						}
					}
					break;
				}
				y[ offsetY + k * strideY ] = temp / ak;
			}
		}
	} else {
		// JOB = 2 or -2: solve transpose system

		if ( job === 2 ) {
			// Forward substitution without perturbation
			for ( k = 0; k < N; k++ ) {
				if ( k >= 2 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + ( k - 1 ) * strideB ] * y[ offsetY + ( k - 1 ) * strideY ] - d[ offsetD + ( k - 2 ) * strideD ] * y[ offsetY + ( k - 2 ) * strideY ];
				} else if ( k === 1 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + ( k - 1 ) * strideB ] * y[ offsetY + ( k - 1 ) * strideY ];
				} else {
					temp = y[ offsetY + k * strideY ];
				}
				ak = a[ offsetA + k * strideA ];
				absak = Math.abs( ak );
				if ( absak < 1.0 ) {
					if ( absak < SFMIN ) {
						if ( absak === 0.0 || Math.abs( temp ) * SFMIN > absak ) {
							return k + 1; // 1-based
						}
						temp *= BIGNUM;
						ak *= BIGNUM;
					} else if ( Math.abs( temp ) > absak * BIGNUM ) {
						return k + 1; // 1-based
					}
				}
				y[ offsetY + k * strideY ] = temp / ak;
			}
		} else {
			// Forward substitution with perturbation (job === -2)
			for ( k = 0; k < N; k++ ) {
				if ( k >= 2 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + ( k - 1 ) * strideB ] * y[ offsetY + ( k - 1 ) * strideY ] - d[ offsetD + ( k - 2 ) * strideD ] * y[ offsetY + ( k - 2 ) * strideY ];
				} else if ( k === 1 ) {
					temp = y[ offsetY + k * strideY ] - b[ offsetB + ( k - 1 ) * strideB ] * y[ offsetY + ( k - 1 ) * strideY ];
				} else {
					temp = y[ offsetY + k * strideY ];
				}
				ak = a[ offsetA + k * strideA ];
				pert = copysign( tol[ 0 ], ak );
				while ( true ) { // eslint-disable-line no-constant-condition
					absak = Math.abs( ak );
					if ( absak < 1.0 ) {
						if ( absak < SFMIN ) {
							if ( absak === 0.0 || Math.abs( temp ) * SFMIN > absak ) {
								ak += pert;
								pert *= 2.0;
								continue;
							}
							temp *= BIGNUM;
							ak *= BIGNUM;
						} else if ( Math.abs( temp ) > absak * BIGNUM ) {
							ak += pert;
							pert *= 2.0;
							continue;
						}
					}
					break;
				}
				y[ offsetY + k * strideY ] = temp / ak;
			}
		}

		// Back sweep: apply L^T P^T
		for ( k = N - 1; k >= 1; k-- ) {
			if ( IN[ offsetIN + ( k - 1 ) * strideIN ] === 0 ) {
				y[ offsetY + ( k - 1 ) * strideY ] -= c[ offsetC + ( k - 1 ) * strideC ] * y[ offsetY + k * strideY ];
			} else {
				temp = y[ offsetY + ( k - 1 ) * strideY ];
				y[ offsetY + ( k - 1 ) * strideY ] = y[ offsetY + k * strideY ];
				y[ offsetY + k * strideY ] = temp - c[ offsetC + ( k - 1 ) * strideC ] * y[ offsetY + k * strideY ];
			}
		}
	}

	return 0;
}


// EXPORTS //

export default dlagts;
