/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var */

// MODULES //

import { hypot, maxnum, minnum, reinterpret } from '../../../util.js';
import zswap from '../../../blas/zswap/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import dznrm2 from '../../../blas/dznrm2/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const SCLFAC = 2.0;
const FACTOR = 0.95;

// Precompute safe minimum / precision thresholds (hoisted to module scope per performance guidance)
const SFMIN1 = dlamch( 'safe-minimum' ) / dlamch( 'precision' );
const SFMAX1 = ONE / SFMIN1;
const SFMIN2 = SFMIN1 * SCLFAC;
const SFMAX2 = ONE / SFMIN2;


// MAIN //

/**
* Balances a general complex matrix A.
*
* This involves, first, permuting A by a similarity transformation to
* isolate eigenvalues in the first 1 to ILO-1 and last IHI+1 to N
* elements on the diagonal; and second, applying a diagonal similarity
* transformation to rows and columns ILO to IHI to make the rows and
* columns as close in norm as possible.
*
* @private
* @param {('none'|'permute'|'scale'|'both')} job - `'none'`, `'permute'`, `'scale'`, or `'both'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Complex128Array} A - input matrix (modified in-place)
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Int32Array} ilo - output (length-1 array): `ilo` (0-based)
* @param {Int32Array} ihi - output (length-1 array): iLO and IHI are set to integers such that on exit A(i,j) = 0 if i > j and j = 0,...,ilo-1 or i = ihi+1,...,N-1 (0-based)
* @param {Float64Array} SCALE - output array of length N (permutation/scaling info); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideSCALE - stride for SCALE
* @param {NonNegativeInteger} offsetSCALE - starting index for SCALE
* @returns {integer} status code (0 = success)
*/
function zgebal( job, N, A, strideA1, strideA2, offsetA, ilo, ihi, SCALE, strideSCALE, offsetSCALE ) {
	let canswap, noconv, ica, ira, ca, ra, re, im, c, f, g, r, s, i, j, k, l, p;

	// Get Float64 view and compute double-based strides/offsets
	const Av = reinterpret( A, 0 );
	const sA1 = strideA1 * 2;
	const sA2 = strideA2 * 2;
	const oA = offsetA * 2;
	const oS = offsetSCALE;
	const sS = strideSCALE;

	// Quick return: N=0
	if ( N === 0 ) {
		ilo[ 0 ] = 0; // 0-based (CONVENTIONS S12)
		ihi[ 0 ] = -1;
		return 0;
	}

	// JOB='N': no balancing
	if ( job === 'none' ) {
		for ( i = 0; i < N; i++ ) {
			SCALE[ oS + ( i * sS ) ] = ONE;
		}
		ilo[ 0 ] = 0;
		ihi[ 0 ] = N - 1;
		return 0;
	}

	// Permutation to isolate eigenvalues if possible.
	// k and l are 1-based indices matching Fortran convention.
	k = 1;
	l = N;

	if ( job !== 'scale' ) {
		// ============================================================
		// Search for rows isolating an eigenvalue and push them down.
		// (Row search: find row i where A(i,j)=0 for all j!=i, j=1..L)
		// ============================================================
		noconv = true;
		while ( noconv ) {
			noconv = false;
			for ( i = l; i >= 1; i-- ) {
				canswap = true;
				for ( j = 1; j <= l; j++ ) {
					if ( i !== j ) {
						p = oA + ( i - 1 ) * sA1 + ( j - 1 ) * sA2;
						re = Av[ p ];
						im = Av[ p + 1 ];
						if ( re !== ZERO || im !== ZERO ) {
							canswap = false;
							break;
						}
					}
				}
				if ( canswap ) {
					SCALE[ oS + ( l - 1 ) * sS ] = i - 1; // stored 0-based (CONVENTIONS S12)
					if ( i !== l ) {
						// Swap columns i and l (rows 1..L) — complex element strides
						zswap( l, A, strideA1, offsetA + ( i - 1 ) * strideA2, A, strideA1, offsetA + ( l - 1 ) * strideA2 );

						// Swap rows i and l (columns k..N)
						zswap( N - k + 1, A, strideA2, offsetA + ( i - 1 ) * strideA1 + ( k - 1 ) * strideA2, A, strideA2, offsetA + ( l - 1 ) * strideA1 + ( k - 1 ) * strideA2 );
					}
					noconv = true;

					if ( l === 1 ) {
						ilo[ 0 ] = 0;
						ihi[ 0 ] = 0;
						return 0;
					}
					l -= 1;
				}
			}
		}

		// ============================================================
		// Search for columns isolating an eigenvalue and push them left.
		// ============================================================
		noconv = true;
		while ( noconv ) {
			noconv = false;
			for ( j = k; j <= l; j++ ) {
				canswap = true;
				for ( i = k; i <= l; i++ ) {
					if ( i !== j ) {
						p = oA + ( i - 1 ) * sA1 + ( j - 1 ) * sA2;
						re = Av[ p ];
						im = Av[ p + 1 ];
						if ( re !== ZERO || im !== ZERO ) {
							canswap = false;
							break;
						}
					}
				}
				if ( canswap ) {
					SCALE[ oS + ( k - 1 ) * sS ] = j - 1; // stored 0-based (CONVENTIONS S12)
					if ( j !== k ) {
						// Swap columns j and k (rows 1..L)
						zswap( l, A, strideA1, offsetA + ( j - 1 ) * strideA2, A, strideA1, offsetA + ( k - 1 ) * strideA2 );

						// Swap rows j and k (columns k..N)
						zswap( N - k + 1, A, strideA2, offsetA + ( j - 1 ) * strideA1 + ( k - 1 ) * strideA2, A, strideA2, offsetA + ( k - 1 ) * strideA1 + ( k - 1 ) * strideA2 );
					}
					noconv = true;
					k += 1;
				}
			}
		}
	}

	// Initialize SCALE for non-permuted submatrix
	for ( i = k; i <= l; i++ ) {
		SCALE[ oS + ( i - 1 ) * sS ] = ONE;
	}

	// If we only had to permute, we are done
	if ( job === 'permute' ) {
		ilo[ 0 ] = k - 1; // 0-based (CONVENTIONS S12)
		ihi[ 0 ] = l - 1;
		return 0;
	}

	// ============================================================
	// Balance the submatrix in rows k to l.
	// Iterative loop for norm reduction.
	// ============================================================
	noconv = true;
	while ( noconv ) {
		noconv = false;

		for ( i = k; i <= l; i++ ) {
			// Compute column norm (rows k..l of column i) — complex element strides
			c = dznrm2( l - k + 1, A, strideA1, offsetA + ( k - 1 ) * strideA1 + ( i - 1 ) * strideA2 );

			// Compute row norm (columns k..l of row i)
			r = dznrm2( l - k + 1, A, strideA2, offsetA + ( i - 1 ) * strideA1 + ( k - 1 ) * strideA2 );

			// Izamax returns 0-based index in JS; strides in complex elements
			ica = izamax( l, A, strideA1, offsetA + ( i - 1 ) * strideA2 );

			// ica is 0-based, compute complex abs of A(ica+1, i) from Float64 view
			p = oA + ica * sA1 + ( i - 1 ) * sA2;
			re = Av[ p ];
			im = Av[ p + 1 ];
			ca = hypot( re, im );

			ira = izamax( N - k + 1, A, strideA2, offsetA + ( i - 1 ) * strideA1 + ( k - 1 ) * strideA2 );

			// ira is 0-based offset from k, so actual column index (0-based) is ira + (k-1)
			p = oA + ( i - 1 ) * sA1 + ( ira + k - 1 ) * sA2;
			re = Av[ p ];
			im = Av[ p + 1 ];
			ra = hypot( re, im );

			// Guard against zero C or R due to underflow
			if ( c === ZERO || r === ZERO ) {
				continue;
			}

			// Exit if NaN to avoid infinite loop
			if ( ( c + ca + r + ra ) !== ( c + ca + r + ra ) ) {
				ilo[ 0 ] = k - 1; // 0-based (CONVENTIONS S12)
				ihi[ 0 ] = l - 1;
				return -3;
			}

			g = r / SCLFAC;
			f = ONE;
			s = c + r;

			while ( c < g && maxnum( maxnum( f, c ), ca ) < SFMAX2 && minnum( minnum( r, g ), ra ) > SFMIN2 ) {
				f *= SCLFAC;
				c *= SCLFAC;
				ca *= SCLFAC;
				r /= SCLFAC;
				g /= SCLFAC;
				ra /= SCLFAC;
			}

			g = c / SCLFAC;

			while ( g >= r && maxnum( r, ra ) < SFMAX2 && minnum( minnum( minnum( f, c ), g ), ca ) > SFMIN2 ) {
				f /= SCLFAC;
				c /= SCLFAC;
				g /= SCLFAC;
				ca /= SCLFAC;
				r *= SCLFAC;
				ra *= SCLFAC;
			}

			// Now balance
			if ( ( c + r ) >= FACTOR * s ) {
				continue;
			}
			if ( f < ONE && SCALE[ oS + ( i - 1 ) * sS ] < ONE ) {
				if ( f * SCALE[ oS + ( i - 1 ) * sS ] <= SFMIN1 ) {
					continue;
				}
			}
			if ( f > ONE && SCALE[ oS + ( i - 1 ) * sS ] > ONE ) {
				if ( SCALE[ oS + ( i - 1 ) * sS ] >= SFMAX1 / f ) {
					continue;
				}
			}

			g = ONE / f;
			SCALE[ oS + ( i - 1 ) * sS ] *= f;
			noconv = true;

			// Scale row i (columns k..N) by g — complex element strides
			zdscal( N - k + 1, g, A, strideA2, offsetA + ( i - 1 ) * strideA1 + ( k - 1 ) * strideA2 );

			// Scale column i (rows 1..L) by f
			zdscal( l, f, A, strideA1, offsetA + ( i - 1 ) * strideA2 );
		}
	}

	ilo[ 0 ] = k - 1; // 0-based (CONVENTIONS S12)
	ihi[ 0 ] = l - 1;
	return 0;
}


// EXPORTS //

export default zgebal;
