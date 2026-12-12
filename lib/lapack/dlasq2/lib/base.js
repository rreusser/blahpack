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
import dlamch from '../../dlamch/lib/base.js';
import dlasq3 from '../../dlasq3/lib/base.js';
import dlasrt from '../../dlasrt/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const CBIAS = 1.50;
const ZERO = 0.0;
const HALF = 0.5;
const ONE = 1.0;
const TWO = 2.0;
const FOUR = 4.0;
const HUNDRD = 100.0;
const NBIG_FACTOR = 100; // Fortran: NBIG = 100*( N0-I0+1 ), the dqds iteration limit per block

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const N0_OUT = new Int32Array( 1 );
const PP_OUT = new Int32Array( 1 );
const DMIN_OUT = new Float64Array( 1 );
const SIGMA_OUT = new Float64Array( 1 );
const DESIG_OUT = new Float64Array( 1 );
const QMAX_OUT = new Float64Array( 1 );
const NFAIL_OUT = new Int32Array( 1 );
const ITER_OUT = new Int32Array( 1 );
const NDIV_OUT = new Int32Array( 1 );
const TTYPE_OUT = new Int32Array( 1 );
const DMIN1_OUT = new Float64Array( 1 );
const DMIN2_OUT = new Float64Array( 1 );
const DN_OUT = new Float64Array( 1 );
const DN1_OUT = new Float64Array( 1 );
const DN2_OUT = new Float64Array( 1 );
const G_OUT = new Float64Array( 1 );
const TAU_OUT = new Float64Array( 1 );


// MAIN //

/**
* Computes all the eigenvalues of the symmetric positive definite tridiagonal
* matrix associated with the qd array Z to high relative accuracy.
*
* @private
* @param {NonNegativeInteger} N - number of rows and columns
* @param {Float64Array} z - qd array of dimension 4*N
* @param {integer} strideZ - stride length for `z`
* @param {NonNegativeInteger} offsetZ - starting index for `z`
* @returns {integer} info - status code (0 = success)
*/
function dlasq2( N, z, strideZ, offsetZ ) {
	const n0Out = N0_OUT;
	const ppOut = PP_OUT;
	const dminOut = DMIN_OUT;
	const sigmaOut = SIGMA_OUT;
	const desigOut = DESIG_OUT;
	const qmaxOut = QMAX_OUT;
	const nfailOut = NFAIL_OUT;
	const iterOut = ITER_OUT;
	const ndivOut = NDIV_OUT;
	const ttypeOut = TTYPE_OUT;
	const dmin1Out = DMIN1_OUT;
	const dmin2Out = DMIN2_OUT;
	const dnOut = DN_OUT;
	const dn1Out = DN1_OUT;
	const dn2Out = DN2_OUT;
	const gOut = G_OUT;
	const tauOut = TAU_OUT;
	let deemin, oldemn, iwhila, iwhilb, desig, dmin1, dmin2, sigma, tempq;
	let tempe, ttype, nfail, emax, emin, info, iter, nbig, ndiv, ipn4, kmin;
	let dmin, qmax, qmin, temp, zmax, splt, dee, tau, dn1, dn2, pp, i0, i1, i4;
	let i1prev;
	let ieee, n0, n1, dn, d, e, g, k, s, t;

	// The reference's Z( k ) (1-based) is z[ oz + ( k * strideZ ) ]. Indexing directly, rather than through accessor closures, leaves V8 its inlining budget for the calls that need it.
	const oz = offsetZ - strideZ;

	info = 0;
	const eps = dlamch( 'precision' );
	const safmin = dlamch( 'safe-minimum' );
	const tol = eps * HUNDRD;
	const tol2 = tol * tol;

	if ( N < 0 ) {
		return -1;
	}
	if ( N === 0 ) {
		return 0;
	}
	if ( N === 1 ) {
		// 1-by-1 case
		if ( z[ oz + strideZ ] < ZERO ) {
			return -201;
		}
		return 0;
	}
	if ( N === 2 ) {
		// 2-by-2 case
		if ( z[ oz + strideZ ] < ZERO ) {
			return -201;
		}
		if ( z[ oz + ( 2 * strideZ ) ] < ZERO ) {
			return -202;
		}
		if ( z[ oz + ( 3 * strideZ ) ] < ZERO ) {
			return -203;
		}
		if ( z[ oz + ( 3 * strideZ ) ] > z[ oz + strideZ ] ) {
			d = z[ oz + ( 3 * strideZ ) ];
			z[ oz + ( 3 * strideZ ) ] = z[ oz + strideZ ];
			z[ oz + strideZ ] = d;
		}
		z[ oz + ( 5 * strideZ ) ] = z[ oz + strideZ ] + z[ oz + ( 2 * strideZ ) ] + z[ oz + ( 3 * strideZ ) ];
		if ( z[ oz + ( 2 * strideZ ) ] > z[ oz + ( 3 * strideZ ) ] * tol2 ) {
			t = HALF * ( ( z[ oz + strideZ ] - z[ oz + ( 3 * strideZ ) ] ) + z[ oz + ( 2 * strideZ ) ] );
			s = z[ oz + ( 3 * strideZ ) ] * ( z[ oz + ( 2 * strideZ ) ] / t );
			if ( s <= t ) {
				s = z[ oz + ( 3 * strideZ ) ] * ( z[ oz + ( 2 * strideZ ) ] / ( t * ( ONE + Math.sqrt( ONE + (s / t) ) ) ) );
			} else {
				s = z[ oz + ( 3 * strideZ ) ] * ( z[ oz + ( 2 * strideZ ) ] / ( t + (Math.sqrt( t ) * Math.sqrt( t + s )) ) );
			}
			t = z[ oz + strideZ ] + ( s + z[ oz + ( 2 * strideZ ) ] );
			z[ oz + ( 3 * strideZ ) ] = z[ oz + ( 3 * strideZ ) ] * ( z[ oz + strideZ ] / t );
			z[ oz + strideZ ] = t;
		}
		z[ oz + ( 2 * strideZ ) ] = z[ oz + ( 3 * strideZ ) ];
		z[ oz + ( 6 * strideZ ) ] = z[ oz + ( 2 * strideZ ) ] + z[ oz + strideZ ];
		return 0;
	}

	// Check for negative data and compute sums of q's and e's
	z[ oz + ( ( 2 * N ) * strideZ ) ] = ZERO;
	emin = z[ oz + ( 2 * strideZ ) ];
	qmax = ZERO;
	zmax = ZERO;
	d = ZERO;
	e = ZERO;

	for ( k = 1; k <= 2 * ( N - 1 ); k += 2 ) {
		if ( z[ oz + ( k * strideZ ) ] < ZERO ) {
			return -( 200 + k );
		}
		if ( z[ oz + ( ( k + 1 ) * strideZ ) ] < ZERO ) {
			return -( 200 + k + 1 );
		}
		d += z[ oz + ( k * strideZ ) ];
		e += z[ oz + ( ( k + 1 ) * strideZ ) ];
		qmax = maxnum( qmax, z[ oz + ( k * strideZ ) ] );
		emin = minnum( emin, z[ oz + ( ( k + 1 ) * strideZ ) ] );
		zmax = maxnum( maxnum( qmax, zmax ), z[ oz + ( ( k + 1 ) * strideZ ) ] );
	}
	if ( z[ oz + ( ( (2 * N) - 1 ) * strideZ ) ] < ZERO ) {
		return -( 200 + (2 * N) - 1 );
	}
	d += z[ oz + ( ( (2 * N) - 1 ) * strideZ ) ];
	qmax = maxnum( qmax, z[ oz + ( ( (2 * N) - 1 ) * strideZ ) ] );
	zmax = maxnum( qmax, zmax );

	// Check for diagonality
	if ( e === ZERO ) {
		for ( k = 2; k <= N; k++ ) {
			z[ oz + ( k * strideZ ) ] = z[ oz + ( ( (2 * k) - 1 ) * strideZ ) ];
		}
		dlasrt( 'decreasing', N, z, strideZ, offsetZ );
		z[ oz + ( ( (2 * N) - 1 ) * strideZ ) ] = d;
		return 0;
	}

	const trace = d + e;

	// Check for zero data
	if ( trace === ZERO ) {
		z[ oz + ( ( (2 * N) - 1 ) * strideZ ) ] = ZERO;
		return 0;
	}

	// Check whether the machine is IEEE conformable:
	ieee = ( ilaenv( 10, 'DLASQ2', 'N', 1, 2, 3, 4 ) === 1 ); // the reference's literal OPTS, a Fortran letter ILAENV takes as such

	// Rearrange data for locality: Z=(q1,qq1,e1,ee1,q2,qq2,e2,ee2,...)
	for ( k = 2 * N; k >= 2; k -= 2 ) {
		z[ oz + ( ( (2 * k) ) * strideZ ) ] = ZERO;
		z[ oz + ( ( (2 * k) - 1 ) * strideZ ) ] = z[ oz + ( k * strideZ ) ];
		z[ oz + ( ( (2 * k) - 2 ) * strideZ ) ] = ZERO;
		z[ oz + ( ( (2 * k) - 3 ) * strideZ ) ] = z[ oz + ( ( k - 1 ) * strideZ ) ];
	}

	i0 = 1;
	n0 = N;

	// Reverse the qd-array, if warranted
	if ( (CBIAS * z[ oz + ( ( (4 * i0) - 3 ) * strideZ ) ]) < z[ oz + ( ( (4 * n0) - 3 ) * strideZ ) ] ) {
		ipn4 = 4 * ( i0 + n0 );
		for ( i4 = 4 * i0; i4 <= 2 * ( i0 + n0 - 1 ); i4 += 4 ) {
			temp = z[ oz + ( ( i4 - 3 ) * strideZ ) ];
			z[ oz + ( ( i4 - 3 ) * strideZ ) ] = z[ oz + ( ( ipn4 - i4 - 3 ) * strideZ ) ];
			z[ oz + ( ( ipn4 - i4 - 3 ) * strideZ ) ] = temp;
			temp = z[ oz + ( ( i4 - 1 ) * strideZ ) ];
			z[ oz + ( ( i4 - 1 ) * strideZ ) ] = z[ oz + ( ( ipn4 - i4 - 5 ) * strideZ ) ];
			z[ oz + ( ( ipn4 - i4 - 5 ) * strideZ ) ] = temp;
		}
	}

	// Initial split checking via dqd and Li's test
	pp = 0;

	for ( k = 1; k <= 2; k++ ) {
		d = z[ oz + ( ( (4 * n0) + pp - 3 ) * strideZ ) ];
		for ( i4 = (4 * ( n0 - 1 )) + pp; i4 >= (4 * i0) + pp; i4 -= 4 ) {
			if ( z[ oz + ( ( i4 - 1 ) * strideZ ) ] <= tol2 * d ) {
				z[ oz + ( ( i4 - 1 ) * strideZ ) ] = -ZERO;
				d = z[ oz + ( ( i4 - 3 ) * strideZ ) ];
			} else {
				d = z[ oz + ( ( i4 - 3 ) * strideZ ) ] * ( d / ( d + z[ oz + ( ( i4 - 1 ) * strideZ ) ] ) );
			}
		}

		// Dqd maps Z to ZZ plus Li's test
		emin = z[ oz + ( ( (4 * i0) + pp + 1 ) * strideZ ) ];
		d = z[ oz + ( ( (4 * i0) + pp - 3 ) * strideZ ) ];
		for ( i4 = (4 * i0) + pp; i4 <= (4 * ( n0 - 1 )) + pp; i4 += 4 ) {
			z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ] = d + z[ oz + ( ( i4 - 1 ) * strideZ ) ];
			if ( z[ oz + ( ( i4 - 1 ) * strideZ ) ] <= (tol2 * d) ) {
				z[ oz + ( ( i4 - 1 ) * strideZ ) ] = -ZERO;
				z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ] = d;
				z[ oz + ( ( i4 - (2 * pp) ) * strideZ ) ] = ZERO;
				d = z[ oz + ( ( i4 + 1 ) * strideZ ) ];
			} else if ( (safmin * z[ oz + ( ( i4 + 1 ) * strideZ ) ]) < z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ] &&
				(safmin * z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ]) < z[ oz + ( ( i4 + 1 ) * strideZ ) ] ) {
				temp = z[ oz + ( ( i4 + 1 ) * strideZ ) ] / z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ];
				z[ oz + ( ( i4 - (2 * pp) ) * strideZ ) ] = (z[ oz + ( ( i4 - 1 ) * strideZ ) ] * temp);
				d *= temp;
			} else {
				z[ oz + ( ( i4 - (2 * pp) ) * strideZ ) ] = z[ oz + ( ( i4 + 1 ) * strideZ ) ] * ( z[ oz + ( ( i4 - 1 ) * strideZ ) ] / z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ] );
				d = z[ oz + ( ( i4 + 1 ) * strideZ ) ] * ( d / z[ oz + ( ( i4 - (2 * pp) - 2 ) * strideZ ) ] );
			}
			emin = minnum( emin, z[ oz + ( ( i4 - (2 * pp) ) * strideZ ) ] );
		}
		z[ oz + ( ( (4 * n0) - pp - 2 ) * strideZ ) ] = d;

		// Now find qmax
		qmax = z[ oz + ( ( (4 * i0) - pp - 2 ) * strideZ ) ];
		for ( i4 = (4 * i0) - pp + 2; i4 <= (4 * n0) - pp - 2; i4 += 4 ) {
			qmax = maxnum( qmax, z[ oz + ( i4 * strideZ ) ] );
		}

		// Prepare for the next iteration on K
		pp = 1 - pp;
	}

	// Initialize variables to pass to DLASQ3
	ttype = 0;
	dmin1 = ZERO;
	dmin2 = ZERO;
	dn = ZERO;
	dn1 = ZERO;
	dn2 = ZERO;
	g = ZERO;
	tau = ZERO;

	iter = 2;
	nfail = 0;
	ndiv = 2 * ( n0 - i0 );

	// Main outer loop (DO 160 IWHILA = 1, N + 1)
	for ( iwhila = 1; iwhila <= N + 1; iwhila++ ) {
		if ( n0 < 1 ) {
			// GO TO 170 — success path
			// Move q's to the front
			for ( k = 2; k <= N; k++ ) {
				z[ oz + ( k * strideZ ) ] = z[ oz + ( ( (4 * k) - 3 ) * strideZ ) ];
			}

			// Sort and compute sum of eigenvalues
			dlasrt( 'decreasing', N, z, strideZ, offsetZ );

			e = ZERO;
			for ( k = N; k >= 1; k-- ) {
				e += z[ oz + ( k * strideZ ) ];
			}

			// Store trace, sum(eigenvalues) and information on performance
			z[ oz + ( ( (2 * N) + 1 ) * strideZ ) ] = trace;
			z[ oz + ( ( (2 * N) + 2 ) * strideZ ) ] = e;
			z[ oz + ( ( (2 * N) + 3 ) * strideZ ) ] = iter;
			z[ oz + ( ( (2 * N) + 4 ) * strideZ ) ] = ndiv / ( N * N );
			z[ oz + ( ( (2 * N) + 5 ) * strideZ ) ] = (HUNDRD * nfail) / iter;
			return 0;
		}

		// E(N0) holds the value of SIGMA when submatrix in I0:N0
		// Splits from the rest of the array, but is negated.
		desig = ZERO;
		if ( n0 === N ) {
			sigma = ZERO;
		} else {
			sigma = -z[ oz + ( ( (4 * n0) - 1 ) * strideZ ) ];
		}
		if ( sigma < ZERO ) {
			info = 1;
			return info;
		}

		// Find last unreduced submatrix's top index I0, find QMAX and
		// EMIN. Find Gershgorin-type bound if Q's much greater than E's.
		emax = ZERO;
		if ( n0 > i0 ) {
			emin = Math.abs( z[ oz + ( ( (4 * n0) - 5 ) * strideZ ) ] );
		} else {
			emin = ZERO;
		}
		qmin = z[ oz + ( ( (4 * n0) - 3 ) * strideZ ) ];
		qmax = qmin;

		// DO 90 loop
		for ( i4 = 4 * n0; i4 >= 8; i4 -= 4 ) {
			if ( z[ oz + ( ( i4 - 5 ) * strideZ ) ] <= ZERO ) {
				// GO TO 100
				break;
			}
			if ( qmin >= FOUR * emax ) {
				qmin = minnum( qmin, z[ oz + ( ( i4 - 3 ) * strideZ ) ] );
				emax = maxnum( emax, z[ oz + ( ( i4 - 5 ) * strideZ ) ] );
			}
			qmax = maxnum( qmax, z[ oz + ( ( i4 - 7 ) * strideZ ) ] + z[ oz + ( ( i4 - 5 ) * strideZ ) ] );
			emin = minnum( emin, z[ oz + ( ( i4 - 5 ) * strideZ ) ] );
		}
		// If the loop completed without break, set i4 = 4
		if ( i4 < 8 ) {
			i4 = 4;
		}

		// Label 100
		i0 = i4 / 4;
		pp = 0;

		if ( n0 - i0 > 1 ) {
			dee = z[ oz + ( ( (4 * i0) - 3 ) * strideZ ) ];
			deemin = dee;
			kmin = i0;
			for ( i4 = (4 * i0) + 1; i4 <= (4 * n0) - 3; i4 += 4 ) {
				dee = z[ oz + ( i4 * strideZ ) ] * ( dee / ( dee + z[ oz + ( ( i4 - 2 ) * strideZ ) ] ) );
				if ( dee <= deemin ) {
					deemin = dee;
					kmin = ( ( i4 + 3 ) / 4 ) | 0;
				}
			}
			if ( (( kmin - i0 ) * 2) < n0 - kmin &&
				deemin <= (HALF * z[ oz + ( ( (4 * n0) - 3 ) * strideZ ) ]) ) {
				ipn4 = 4 * ( i0 + n0 );
				pp = 2;
				for ( i4 = 4 * i0; i4 <= 2 * ( i0 + n0 - 1 ); i4 += 4 ) {
					temp = z[ oz + ( ( i4 - 3 ) * strideZ ) ];
					z[ oz + ( ( i4 - 3 ) * strideZ ) ] = z[ oz + ( ( ipn4 - i4 - 3 ) * strideZ ) ];
					z[ oz + ( ( ipn4 - i4 - 3 ) * strideZ ) ] = temp;
					temp = z[ oz + ( ( i4 - 2 ) * strideZ ) ];
					z[ oz + ( ( i4 - 2 ) * strideZ ) ] = z[ oz + ( ( ipn4 - i4 - 2 ) * strideZ ) ];
					z[ oz + ( ( ipn4 - i4 - 2 ) * strideZ ) ] = temp;
					temp = z[ oz + ( ( i4 - 1 ) * strideZ ) ];
					z[ oz + ( ( i4 - 1 ) * strideZ ) ] = z[ oz + ( ( ipn4 - i4 - 5 ) * strideZ ) ];
					z[ oz + ( ( ipn4 - i4 - 5 ) * strideZ ) ] = temp;
					temp = z[ oz + ( i4 * strideZ ) ];
					z[ oz + ( i4 * strideZ ) ] = z[ oz + ( ( ipn4 - i4 - 4 ) * strideZ ) ];
					z[ oz + ( ( ipn4 - i4 - 4 ) * strideZ ) ] = temp;
				}
			}
		}

		// Put -(initial shift) into DMIN
		dmin = -maxnum( ZERO, qmin - (TWO * Math.sqrt( qmin ) * Math.sqrt( emax )) );

		// Inner loop: call dlasq3 repeatedly
		nbig = NBIG_FACTOR * ( n0 - i0 + 1 );
		for ( iwhilb = 1; iwhilb <= nbig; iwhilb++ ) {
			if ( i0 > n0 ) {
				// GO TO 150
				break;
			}

			// Call dlasq3
			// dlasq3 takes i0 and n0 0-based (CONVENTIONS S12); this body indexes 1-based
			n0Out[ 0 ] = n0 - 1;
			ppOut[ 0 ] = pp;
			dminOut[ 0 ] = dmin;
			sigmaOut[ 0 ] = sigma;
			desigOut[ 0 ] = desig;
			qmaxOut[ 0 ] = qmax;
			nfailOut[ 0 ] = nfail;
			iterOut[ 0 ] = iter;
			ndivOut[ 0 ] = ndiv;
			ttypeOut[ 0 ] = ttype;
			dmin1Out[ 0 ] = dmin1;
			dmin2Out[ 0 ] = dmin2;
			dnOut[ 0 ] = dn;
			dn1Out[ 0 ] = dn1;
			dn2Out[ 0 ] = dn2;
			gOut[ 0 ] = g;
			tauOut[ 0 ] = tau;
			dlasq3( i0 - 1, n0Out, z, strideZ, offsetZ, ppOut, dminOut, sigmaOut, desigOut, qmaxOut, nfailOut, iterOut, ndivOut, ieee, ttypeOut, dmin1Out, dmin2Out, dnOut, dn1Out, dn2Out, gOut, tauOut );

			n0 = n0Out[ 0 ] + 1;
			pp = ppOut[ 0 ];
			dmin = dminOut[ 0 ];
			sigma = sigmaOut[ 0 ];
			desig = desigOut[ 0 ];
			qmax = qmaxOut[ 0 ];
			nfail = nfailOut[ 0 ];
			iter = iterOut[ 0 ];
			ndiv = ndivOut[ 0 ];
			ttype = ttypeOut[ 0 ];
			dmin1 = dmin1Out[ 0 ];
			dmin2 = dmin2Out[ 0 ];
			dn = dnOut[ 0 ];
			dn1 = dn1Out[ 0 ];
			dn2 = dn2Out[ 0 ];
			g = gOut[ 0 ];
			tau = tauOut[ 0 ];

			pp = 1 - pp;

			// When EMIN is very small check for splits
			if ( pp === 0 && n0 - i0 >= 3 ) {
				if ( z[ oz + ( ( (4 * n0) ) * strideZ ) ] <= (tol2 * qmax) ||
					z[ oz + ( ( (4 * n0) - 1 ) * strideZ ) ] <= (tol2 * sigma) ) {
					splt = i0 - 1;
					qmax = z[ oz + ( ( (4 * i0) - 3 ) * strideZ ) ];
					emin = z[ oz + ( ( (4 * i0) - 1 ) * strideZ ) ];
					oldemn = z[ oz + ( ( (4 * i0) ) * strideZ ) ];
					for ( i4 = 4 * i0; i4 <= 4 * ( n0 - 3 ); i4 += 4 ) {
						if ( z[ oz + ( i4 * strideZ ) ] <= (tol2 * z[ oz + ( ( i4 - 3 ) * strideZ ) ]) ||
							z[ oz + ( ( i4 - 1 ) * strideZ ) ] <= (tol2 * sigma) ) {
							z[ oz + ( ( i4 - 1 ) * strideZ ) ] = -sigma;
							splt = ( i4 / 4 ) | 0;
							qmax = ZERO;
							emin = z[ oz + ( ( i4 + 3 ) * strideZ ) ];
							oldemn = z[ oz + ( ( i4 + 4 ) * strideZ ) ];
						} else {
							qmax = maxnum( qmax, z[ oz + ( ( i4 + 1 ) * strideZ ) ] );
							emin = minnum( emin, z[ oz + ( ( i4 - 1 ) * strideZ ) ] );
							oldemn = minnum( oldemn, z[ oz + ( i4 * strideZ ) ] );
						}
					}
					z[ oz + ( ( (4 * n0) - 1 ) * strideZ ) ] = emin;
					z[ oz + ( ( (4 * n0) ) * strideZ ) ] = oldemn;
					i0 = splt + 1;
				}
			}
		}

		// If inner loop exhausted without breaking, we have INFO = 2
		if ( iwhilb > nbig ) {
			// Maximum number of iterations exceeded, restore the shift SIGMA
			// And place the new d's and e's in a qd array.
			info = 2;

			i1 = i0;
			n1 = n0;

			// Label 145 loop
			while ( true ) {
				tempq = z[ oz + ( ( (4 * i0) - 3 ) * strideZ ) ];
				z[ oz + ( ( (4 * i0) - 3 ) * strideZ ) ] = z[ oz + ( ( (4 * i0) - 3 ) * strideZ ) ] + sigma;
				for ( k = i0 + 1; k <= n0; k++ ) {
					tempe = z[ oz + ( ( (4 * k) - 5 ) * strideZ ) ];
					z[ oz + ( ( (4 * k) - 5 ) * strideZ ) ] = z[ oz + ( ( (4 * k) - 5 ) * strideZ ) ] * ( tempq / z[ oz + ( ( (4 * k) - 7 ) * strideZ ) ] );
					tempq = z[ oz + ( ( (4 * k) - 3 ) * strideZ ) ];
					z[ oz + ( ( (4 * k) - 3 ) * strideZ ) ] = z[ oz + ( ( (4 * k) - 3 ) * strideZ ) ] + sigma + tempe - z[ oz + ( ( (4 * k) - 5 ) * strideZ ) ];
				}

				// Prepare to do this on the previous block if there is one
				// Like the reference, every pass re-processes the block I0..N0 with the new SIGMA (ticket 0059)
				if ( i1 > 1 ) {
					n1 = i1 - 1;
					i1prev = i1;
					while ( i1 >= 2 && z[ oz + ( ( (4 * i1) - 5 ) * strideZ ) ] >= ZERO ) {
						i1 -= 1;
					}
					if ( i1 === i1prev ) {
						// A negative Z(4*I1-5) stopped the scan where it started. The passes write only Z(4*K-5) and Z(4*K-3) for K > I0, never this entry, so the reference would repeat this pass forever with the same SIGMA; stop instead (ticket 0059)
						break;
					}
					sigma = -z[ oz + ( ( (4 * n1) - 1 ) * strideZ ) ];

					// GO TO 145 — continue the while loop
				} else {
					break;
				}
			}

			for ( k = 1; k <= N; k++ ) {
				z[ oz + ( ( (2 * k) - 1 ) * strideZ ) ] = z[ oz + ( ( (4 * k) - 3 ) * strideZ ) ];
				if ( k < n0 ) {
					z[ oz + ( ( (2 * k) ) * strideZ ) ] = z[ oz + ( ( (4 * k) - 1 ) * strideZ ) ];
				} else {
					z[ oz + ( ( (2 * k) ) * strideZ ) ] = 0;
				}
			}
			return info;
		}

		// Label 150 — end of IWHILB (successful)
		// Continue to next IWHILA iteration
	}

	// Fell through the IWHILA loop: INFO = 3
	return 3;
}


// EXPORTS //

export default dlasq2;
