/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, new-cap */

// MODULES //

import { maxnum, minnum } from '../../../util.js';


// VARIABLES //

const CNST1 = 0.5630;
const CNST2 = 1.010;
const CNST3 = 1.050;
const QURTR = 0.250;
const THIRD = 0.3330;
const HALF = 0.50;
const HUNDRD = 100.0;


// MAIN //

/**
* Computes an approximation TAU to the smallest eigenvalue using values of d
* from the previous transform. Used by the dqds algorithm (bidiagonal SVD).
*
* @private
* @param {integer} i0 - first index (0-based)
* @param {NonNegativeInteger} n0 - last index (0-based)
* @param {Float64Array} z - qd array
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @param {integer} pp - ping-pong flag (0 or 1)
* @param {integer} n0in - value of n0 at start of eigtest (0-based)
* @param {number} dmin - minimum value of d
* @param {number} dmin1 - minimum value of d, excluding d(n0)
* @param {number} dmin2 - minimum value of d, excluding d(n0) and d(n0-1)
* @param {number} dn - d(n0)
* @param {number} dn1 - d(n0-1)
* @param {number} dn2 - d(n0-2)
* @param {Float64Array} tau - input/output (length-1 array): (input, unused — kept for API compat)
* @param {Int32Array} ttype - input/output (length-1 array): shift type from previous call
* @param {Float64Array} g - input/output (length-1 array): damping parameter preserved between calls
*/
function dlasq4( i0, n0, z, strideZ, offsetZ, pp, n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, ttype, g ) {
	let gap1, gap2, gam, np, i4, a2, b1, b2, s = NaN;

	// i0, n0 and n0in are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	i0 += 1;
	n0 += 1;
	n0in += 1;

	// The reference's Z( k ) (1-based) is z[ oz + ( k * strideZ ) ]. Indexing directly, rather than through accessor closures, leaves V8 its inlining budget for the calls that need it.
	const oz = offsetZ - strideZ;

	// Save the input tau value for early returns (Fortran leaves TAU unchanged)
	const tau0 = tau[ 0 ];

	// A negative DMIN forces the shift to take that absolute value.
	// TTYPE records the type of shift.
	if ( dmin <= 0.0 ) {
		tau[ 0 ] = -dmin;
		ttype[ 0 ] = -1;
		return;
	}

	const nn = (4 * n0) + pp;

	if ( n0in === n0 ) {
		// No eigenvalues deflated.
		if ( dmin === dn || dmin === dn1 ) {
			b1 = Math.sqrt( z[ oz + ( ( nn - 3 ) * strideZ ) ] ) * Math.sqrt( z[ oz + ( ( nn - 5 ) * strideZ ) ] );
			b2 = Math.sqrt( z[ oz + ( ( nn - 7 ) * strideZ ) ] ) * Math.sqrt( z[ oz + ( ( nn - 9 ) * strideZ ) ] );
			a2 = z[ oz + ( ( nn - 7 ) * strideZ ) ] + z[ oz + ( ( nn - 5 ) * strideZ ) ];

			// Cases 2 and 3.
			if ( dmin === dn && dmin1 === dn1 ) {
				gap2 = dmin2 - a2 - ( dmin2 * QURTR );
				if ( gap2 > 0.0 && gap2 > b2 ) {
					gap1 = a2 - dn - ( ( b2 / gap2 ) * b2 );
				} else {
					gap1 = a2 - dn - ( b1 + b2 );
				}
				if ( gap1 > 0.0 && gap1 > b1 ) {
					s = maxnum( dn - ( ( b1 / gap1 ) * b1 ), HALF * dmin );
					ttype[ 0 ] = -2;
				} else {
					s = 0.0;
					if ( dn > b1 ) {
						s = dn - b1;
					}
					if ( a2 > ( b1 + b2 ) ) {
						s = minnum( s, a2 - ( b1 + b2 ) );
					}
					s = maxnum( s, THIRD * dmin );
					ttype[ 0 ] = -3;
				}
			} else {
				// Case 4.
				ttype[ 0 ] = -4;
				s = QURTR * dmin;
				if ( dmin === dn ) {
					gam = dn;
					a2 = 0.0;
					if ( z[ oz + ( ( nn - 5 ) * strideZ ) ] > z[ oz + ( ( nn - 7 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					b2 = z[ oz + ( ( nn - 5 ) * strideZ ) ] / z[ oz + ( ( nn - 7 ) * strideZ ) ];
					np = nn - 9;
				} else {
					np = nn - (2 * pp);
					gam = dn1;
					if ( z[ oz + ( ( np - 4 ) * strideZ ) ] > z[ oz + ( ( np - 2 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					a2 = z[ oz + ( ( np - 4 ) * strideZ ) ] / z[ oz + ( ( np - 2 ) * strideZ ) ];
					if ( z[ oz + ( ( nn - 9 ) * strideZ ) ] > z[ oz + ( ( nn - 11 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					b2 = z[ oz + ( ( nn - 9 ) * strideZ ) ] / z[ oz + ( ( nn - 11 ) * strideZ ) ];
					np = nn - 13;
				}

				// Approximate contribution to norm squared from I < NN-1.
				a2 += b2;
				for ( i4 = np; i4 >= (4 * i0) - 1 + pp; i4 -= 4 ) {
					if ( b2 === 0.0 ) {
						break;
					}
					b1 = b2;
					if ( z[ oz + ( i4 * strideZ ) ] > z[ oz + ( ( i4 - 2 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					b2 *= ( z[ oz + ( i4 * strideZ ) ] / z[ oz + ( ( i4 - 2 ) * strideZ ) ] );
					a2 += b2;
					if ( HUNDRD * maxnum( b2, b1 ) < a2 || CNST1 < a2 ) {
						break;
					}
				}
				a2 *= CNST3;

				// Rayleigh quotient residual bound.
				if ( a2 < CNST1 ) {
					s = gam * ( 1.0 - Math.sqrt( a2 ) ) / ( 1.0 + a2 );
				}
			}
		} else if ( dmin === dn2 ) {
			// Case 5.
			ttype[ 0 ] = -5;
			s = QURTR * dmin;

			// Compute contribution to norm squared from I > NN-2.
			np = nn - (2 * pp);
			b1 = z[ oz + ( ( np - 2 ) * strideZ ) ];
			b2 = z[ oz + ( ( np - 6 ) * strideZ ) ];
			gam = dn2;
			if ( z[ oz + ( ( np - 8 ) * strideZ ) ] > b2 || z[ oz + ( ( np - 4 ) * strideZ ) ] > b1 ) {
				tau[ 0 ] = tau0;
				return;
			}
			a2 = ( z[ oz + ( ( np - 8 ) * strideZ ) ] / b2 ) * ( 1.0 + (z[ oz + ( ( np - 4 ) * strideZ ) ] / b1) );

			// Approximate contribution to norm squared from I < NN-2.
			if ( n0 - i0 > 2 ) {
				b2 = z[ oz + ( ( nn - 13 ) * strideZ ) ] / z[ oz + ( ( nn - 15 ) * strideZ ) ];
				a2 += b2;
				for ( i4 = nn - 17; i4 >= (4 * i0) - 1 + pp; i4 -= 4 ) {
					if ( b2 === 0.0 ) {
						break;
					}
					b1 = b2;
					if ( z[ oz + ( i4 * strideZ ) ] > z[ oz + ( ( i4 - 2 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					b2 *= ( z[ oz + ( i4 * strideZ ) ] / z[ oz + ( ( i4 - 2 ) * strideZ ) ] );
					a2 += b2;
					if ( HUNDRD * maxnum( b2, b1 ) < a2 || CNST1 < a2 ) {
						break;
					}
				}
				a2 *= CNST3;
			}

			if ( a2 < CNST1 ) {
				s = gam * ( 1.0 - Math.sqrt( a2 ) ) / ( 1.0 + a2 );
			}
		} else {
			// Case 6, no information to guide us.
			if ( ttype[ 0 ] === -6 ) {
				g[ 0 ] += THIRD * ( 1.0 - g[ 0 ] );
			} else if ( ttype[ 0 ] === -18 ) {
				g[ 0 ] = QURTR * THIRD;
			} else {
				g[ 0 ] = QURTR;
			}
			s = g[ 0 ] * dmin;
			ttype[ 0 ] = -6;
		}
	} else if ( n0in === n0 + 1 ) {
		// One eigenvalue just deflated. Use DMIN1, DN1 for DMIN and DN.
		if ( dmin1 === dn1 && dmin2 === dn2 ) {
			// Cases 7 and 8.
			ttype[ 0 ] = -7;
			s = THIRD * dmin1;
			if ( z[ oz + ( ( nn - 5 ) * strideZ ) ] > z[ oz + ( ( nn - 7 ) * strideZ ) ] ) {
				tau[ 0 ] = tau0;
				return;
			}
			b1 = z[ oz + ( ( nn - 5 ) * strideZ ) ] / z[ oz + ( ( nn - 7 ) * strideZ ) ];
			b2 = b1;
			if ( b2 !== 0.0 ) {
				for ( i4 = (4 * n0) - 9 + pp; i4 >= (4 * i0) - 1 + pp; i4 -= 4 ) {
					a2 = b1;
					if ( z[ oz + ( i4 * strideZ ) ] > z[ oz + ( ( i4 - 2 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					b1 *= ( z[ oz + ( i4 * strideZ ) ] / z[ oz + ( ( i4 - 2 ) * strideZ ) ] );
					b2 += b1;
					if ( HUNDRD * maxnum( b1, a2 ) < b2 ) {
						break;
					}
				}
			}
			b2 = Math.sqrt( CNST3 * b2 );
			a2 = dmin1 / ( 1.0 + (b2 * b2) );
			gap2 = (HALF * dmin2) - a2;
			if ( gap2 > 0.0 && gap2 > b2 * a2 ) {
				s = maxnum( s, a2 * ( 1.0 - ((CNST2 * a2) * ( b2 / gap2 ) * b2) ) );
			} else {
				s = maxnum( s, a2 * ( 1.0 - (CNST2 * b2) ) );
				ttype[ 0 ] = -8;
			}
		} else {
			// Case 9.
			s = QURTR * dmin1;
			if ( dmin1 === dn1 ) {
				s = HALF * dmin1;
			}
			ttype[ 0 ] = -9;
		}
	} else if ( n0in === n0 + 2 ) {
		// Two eigenvalues deflated. Use DMIN2, DN2 for DMIN and DN.
		// Cases 10 and 11.
		if ( dmin2 === dn2 && 2.0 * z[ oz + ( ( nn - 5 ) * strideZ ) ] < z[ oz + ( ( nn - 7 ) * strideZ ) ] ) {
			ttype[ 0 ] = -10;
			s = THIRD * dmin2;
			if ( z[ oz + ( ( nn - 5 ) * strideZ ) ] > z[ oz + ( ( nn - 7 ) * strideZ ) ] ) {
				tau[ 0 ] = tau0;
				return;
			}
			b1 = z[ oz + ( ( nn - 5 ) * strideZ ) ] / z[ oz + ( ( nn - 7 ) * strideZ ) ];
			b2 = b1;
			if ( b2 !== 0.0 ) {
				for ( i4 = (4 * n0) - 9 + pp; i4 >= (4 * i0) - 1 + pp; i4 -= 4 ) {
					if ( z[ oz + ( i4 * strideZ ) ] > z[ oz + ( ( i4 - 2 ) * strideZ ) ] ) {
						tau[ 0 ] = tau0;
						return;
					}
					b1 *= ( z[ oz + ( i4 * strideZ ) ] / z[ oz + ( ( i4 - 2 ) * strideZ ) ] );
					b2 += b1;
					if ( HUNDRD * b1 < b2 ) {
						break;
					}
				}
			}
			b2 = Math.sqrt( CNST3 * b2 );
			a2 = dmin2 / ( 1.0 + (b2 * b2) );
			gap2 = z[ oz + ( ( nn - 7 ) * strideZ ) ] + z[ oz + ( ( nn - 9 ) * strideZ ) ] -
				(Math.sqrt( z[ oz + ( ( nn - 11 ) * strideZ ) ] ) * Math.sqrt( z[ oz + ( ( nn - 9 ) * strideZ ) ] )) - a2;
			if ( gap2 > 0.0 && gap2 > b2 * a2 ) {
				s = maxnum( s, a2 * ( 1.0 - ((CNST2 * a2) * ( b2 / gap2 ) * b2) ) );
			} else {
				s = maxnum( s, a2 * ( 1.0 - (CNST2 * b2) ) );
			}
		} else {
			s = QURTR * dmin2;
			ttype[ 0 ] = -11;
		}
	} else if ( n0in > n0 + 2 ) {
		// Case 12, more than two eigenvalues deflated. No information.
		s = 0.0;
		ttype[ 0 ] = -12;
	}

	tau[ 0 ] = s;
}


// EXPORTS //

export default dlasq4;
