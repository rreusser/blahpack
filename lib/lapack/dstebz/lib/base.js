/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dlaebz from './../../dlaebz/lib/base.js';
import dlamch from './../../dlamch/lib/base.js';
import ilaenv from './../../ilaenv/lib/base.js';


// VARIABLES //

const abs = Math.abs;
const log = Math.log;
const sqrt = Math.sqrt;
const floor = Math.floor;

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const HALF = 0.5;
const FUDGE = 2.1;
const RELFAC = 2.0;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const MOUT = new Int32Array( 1 );
const IDUMMA = new Int32Array( 1 );


// FUNCTIONS //

/**
* Converts the reference's 1-based IBLOCK and ISPLIT outputs to 0-based (CONVENTIONS S12).
*
* The computation keeps the reference's 1-based block numbers (0 marks a discarded eigenvalue and `-JB` one that did not converge). On exit, each positive block number `JB` becomes `JB - 1`; a negative value, `-JB`, is left as is, so it reads `-(b+1)` for the 0-based block `b`. Each ISPLIT entry (the last row of a block) becomes 0-based.
*
* @private
* @param {NonNegativeInteger} m - number of eigenvalues found
* @param {NonNegativeInteger} nsp - number of blocks
* @param {Int32Array} IBLOCK - block numbers
* @param {integer} strideIBLOCK - stride for IBLOCK
* @param {NonNegativeInteger} offsetIBLOCK - starting index for IBLOCK
* @param {Int32Array} ISPLIT - splitting points
* @param {integer} strideISPLIT - stride for ISPLIT
* @param {NonNegativeInteger} offsetISPLIT - starting index for ISPLIT
*/
function toZeroBased( m, nsp, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT ) { // eslint-disable-line max-params
	let i;
	for ( i = 0; i < m; i++ ) {
		if ( IBLOCK[ offsetIBLOCK + (i * strideIBLOCK) ] > 0 ) {
			IBLOCK[ offsetIBLOCK + (i * strideIBLOCK) ] -= 1;
		}
	}
	for ( i = 0; i < nsp; i++ ) {
		ISPLIT[ offsetISPLIT + (i * strideISPLIT) ] -= 1;
	}
}


// MAIN //

/**
* Computes selected eigenvalues of a real symmetric tridiagonal matrix T
* by bisection.
*
* @private
* @param {('all'|'value'|'index')} range - `'all'`, `'value'`, or `'index'`
* @param {('block'|'entire')} order - `'block'` or `'entire'`
* @param {NonNegativeInteger} N - order of the tridiagonal matrix
* @param {number} vl - lower bound of interval (range=`'value'`)
* @param {number} vu - upper bound of interval (range=`'value'`)
* @param {integer} il - index of smallest eigenvalue (range=`'index'`, 0-based)
* @param {integer} iu - index of largest eigenvalue (range=`'index'`, 0-based)
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Float64Array} d - diagonal elements, length N
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - starting index for d
* @param {Float64Array} e - off-diagonal elements, length N-1
* @param {integer} strideE - stride for e
* @param {NonNegativeInteger} offsetE - starting index for e
* @param {Int32Array} M - output: number of eigenvalues found (M[0])
* @param {Int32Array} nsplit - output: number of diagonal blocks (nsplit[0])
* @param {Float64Array} w - output: eigenvalues, length N
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - starting index for w
* @param {Int32Array} IBLOCK - output: 0-based block number of each eigenvalue `w[i]` (the reference's values are 1-based); when info is 1 or 3, an eigenvalue that did not converge in 0-based block `b` is marked `~b` (that is, `-(b+1)`: the reference's `-JB`, unchanged)
* @param {integer} strideIBLOCK - stride for IBLOCK
* @param {NonNegativeInteger} offsetIBLOCK - starting index for IBLOCK
* @param {Int32Array} ISPLIT - output: 0-based index of the last row of each block (the reference's values are 1-based); only the first `nsplit[0]` entries are set
* @param {integer} strideISPLIT - stride for ISPLIT
* @param {NonNegativeInteger} offsetISPLIT - starting index for ISPLIT
* @param {Float64Array} WORK - caller-owned contiguous workspace of length 4*N; base.js never allocates. Partitioned to match the reference DSTEBZ: E2 (squared off-diagonals) occupies WORK[0:N] and the dlaebz AB/C interval buffers occupy WORK[N:4*N].
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - caller-owned contiguous workspace of length 3*N; base.js never allocates. Holds the dlaebz NAB (and NVAL, range=`'index'`) count buffers, matching the reference DSTEBZ.
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info
*/
function dstebz( range, order, N, vl, vu, il, iu, abstol, d, strideD, offsetD, e, strideE, offsetE, M, nsplit, w, strideW, offsetW, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) { // eslint-disable-line max-len, max-params
	let nabWork, ncnvrg, toofew, irange, iorder, ibegin, idiscl, idiscu, pivmin;
	let abWork, bnorm, tnorm, iinfo, iwoff, wkill, atoli, itmax, itmp1, jdisc;
	let cWork, iout, info, ioff, iend, tmp1, tmp2, mout, nwl, nwu, wlu = NaN, wul = NaN;
	let in_, nsp, gl, gu, im, wl, wu, ib, ie, iw, jb, je, m, j;

	// il and iu are 0-based (CONVENTIONS S12); the body uses them 1-based, as the reference does
	il += 1;
	iu += 1;

	info = 0;

	// Decode RANGE and ORDER (the public entry points reject any other value
	// And a negative N, so the reference's INFO = -1, -2, -3 cannot occur)
	if ( range === 'all' ) {
		irange = 1;
	} else if ( range === 'value' ) {
		irange = 2;
	} else {
		irange = 3;
	}
	iorder = ( order === 'block' ) ? 2 : 1;

	// Check for errors
	if ( irange === 2 ) {
		if ( vl >= vu ) {
			info = -5;
		}
	} else if ( irange === 3 && ( il < 1 || il > Math.max( 1, N ) ) ) {
		info = -6;
	} else if ( irange === 3 && ( iu < Math.min( N, il ) || iu > N ) ) {
		info = -7;
	}

	if ( info !== 0 ) {
		return info;
	}

	// Initialize error flags
	info = 0;
	ncnvrg = false;
	toofew = false;

	// Quick return if possible
	m = 0;
	M[ 0 ] = 0;
	if ( N === 0 ) {
		return info;
	}

	// Simplifications
	if ( irange === 3 && il === 1 && iu === N ) {
		irange = 1;
	}

	// Get machine constants
	const safemn = dlamch( 'safe-minimum' );
	const ulp = dlamch( 'precision' );
	const rtoli = ulp * RELFAC;
	// NB is the minimum vector length for vector bisection, or 0 if only scalar is to be done:
	let nb = ilaenv( 1, 'DSTEBZ', ' ', N, -1, -1, -1 );
	if ( nb <= 1 ) {
		nb = 0;
	}

	// Special case when N=1
	if ( N === 1 ) {
		nsplit[ 0 ] = 1;
		ISPLIT[ offsetISPLIT ] = 0; // 0-based (reference: ISPLIT(1) = 1)
		if ( irange === 2 && ( vl >= d[ offsetD ] || vu < d[ offsetD ] ) ) {
			M[ 0 ] = 0;
		} else {
			w[ offsetW ] = d[ offsetD ];
			IBLOCK[ offsetIBLOCK ] = 0; // 0-based (reference: IBLOCK(1) = 1)
			M[ 0 ] = 1;
		}
		return info;
	}

	// Compute Splitting Points
	// WORK[0..N-1] stores E2 (squared off-diags), with WORK[N-1]=0
	nsp = 1;
	WORK[ offsetWork + ((N - 1) * strideWork) ] = ZERO;
	pivmin = ONE;

	for ( j = 1; j < N; j++ ) {
		tmp1 = e[ offsetE + ((j - 1) * strideE) ] * e[ offsetE + ((j - 1) * strideE) ];
		if ( ( abs( d[ offsetD + (j * strideD) ] * d[ offsetD + ((j - 1) * strideD) ] ) * ( ulp * ulp ) ) + safemn > tmp1 ) { // Fortran: ABS(D(J)*D(J-1))*(ULP*ULP) + SAFEMN
			ISPLIT[ offsetISPLIT + ((nsp - 1) * strideISPLIT) ] = j;
			nsp += 1;
			WORK[ offsetWork + ((j - 1) * strideWork) ] = ZERO;
		} else {
			WORK[ offsetWork + ((j - 1) * strideWork) ] = tmp1;
			pivmin = maxnum( pivmin, tmp1 );
		}
	}
	ISPLIT[ offsetISPLIT + ((nsp - 1) * strideISPLIT) ] = N;
	nsplit[ 0 ] = nsp;
	pivmin *= safemn;

	// Compute Interval and ATOLI
	if ( irange === 3 ) {
		// range=`'index'`: Compute the interval containing eigenvalues IL through IU
		gu = d[ offsetD ];
		gl = d[ offsetD ];
		tmp1 = ZERO;

		for ( j = 0; j < N - 1; j++ ) {
			tmp2 = sqrt( WORK[ offsetWork + (j * strideWork) ] );
			gu = maxnum( gu, d[ offsetD + (j * strideD) ] + tmp1 + tmp2 );
			gl = minnum( gl, d[ offsetD + (j * strideD) ] - tmp1 - tmp2 );
			tmp1 = tmp2;
		}

		gu = maxnum( gu, d[ offsetD + ((N - 1) * strideD) ] + tmp1 );
		gl = minnum( gl, d[ offsetD + ((N - 1) * strideD) ] - tmp1 );
		tnorm = maxnum( abs( gl ), abs( gu ) );
		gl = gl - FUDGE * tnorm * ulp * N - FUDGE * TWO * pivmin;
		gu = gu + FUDGE * tnorm * ulp * N + FUDGE * pivmin;

		// Compute iteration parameters
		itmax = floor( ( log( tnorm + pivmin ) - log( pivmin ) ) / log( TWO ) ) + 2;
		if ( abstol <= ZERO ) {
			atoli = ulp * tnorm;
		} else {
			atoli = abstol;
		}

		// Set up 2 search intervals for dlaebz IJOB=3. Partition the caller-
		// owned WORK/IWORK to match the reference DSTEBZ layout: E2 occupies
		// WORK[0:N]; AB (2x2 col-major) starts at WORK[N]; C (length 2) at
		// WORK[N+2*MMAX]=WORK[N+4]; NAB (2x2 col-major) at IWORK[0]; NVAL
		// (length 2) at IWORK[4]. The dlaebz WORK/IWORK scratch (unused here
		// while NB = 0) reuses the output arrays W and IBLOCK, as in the
		// reference. base.js never allocates problem-sized workspace.
		abWork = WORK.subarray( offsetWork + N );
		cWork = WORK.subarray( offsetWork + N + 4 );
		nabWork = IWORK.subarray( offsetIWork );
		const nvalWork = IWORK.subarray( offsetIWork + 4 );
		mout = MOUT;
		mout[ 0 ] = 0;

		abWork[ 0 ] = gl; // AB(1,1)
		abWork[ 1 ] = gl; // AB(2,1)
		abWork[ 2 ] = gu; // AB(1,2)
		abWork[ 3 ] = gu; // AB(2,2)
		cWork[ 0 ] = gl;
		cWork[ 1 ] = gu;
		nabWork[ 0 ] = -1; // NAB(1,1)
		nabWork[ 1 ] = -1; // NAB(2,1)
		nabWork[ 2 ] = N + 1; // NAB(1,2)
		nabWork[ 3 ] = N + 1; // NAB(2,2)
		nvalWork[ 0 ] = il - 1;
		nvalWork[ 1 ] = iu;

		iinfo = dlaebz( 3, itmax, N, 2, 2, nb, atoli, rtoli, pivmin, d, strideD, offsetD, e, strideE, offsetE, WORK, strideWork, offsetWork, nvalWork, 1, 0, abWork, 1, 2, 0, cWork, 1, 0, mout, nabWork, 1, 2, 0, w, strideW, offsetW, IBLOCK, strideIBLOCK, offsetIBLOCK );

		if ( nvalWork[ 1 ] === iu ) {
			wl = abWork[ 0 ];
			wlu = abWork[ 2 ];
			nwl = nabWork[ 0 ];
			wu = abWork[ 3 ];
			wul = abWork[ 1 ];
			nwu = nabWork[ 3 ];
		} else {
			wl = abWork[ 1 ];
			wlu = abWork[ 3 ];
			nwl = nabWork[ 1 ];
			wu = abWork[ 2 ];
			wul = abWork[ 0 ];
			nwu = nabWork[ 2 ];
		}

		if ( nwl < 0 || nwl >= N || nwu < 1 || nwu > N ) {
			info = 4;
			M[ 0 ] = m;
			toZeroBased( 0, nsp, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT );
			return info;
		}
	} else {
		// RANGE='A' or 'V' -- Set ATOLI
		tnorm = maxnum(abs( d[ offsetD ] ) + abs( e[ offsetE ] ), abs( d[ offsetD + ((N - 1) * strideD) ] ) + abs( e[ offsetE + ((N - 2) * strideE) ] ));

		for ( j = 1; j < N - 1; j++ ) {
			tnorm = maxnum( tnorm, abs( d[ offsetD + (j * strideD) ] ) + abs( e[ offsetE + ((j - 1) * strideE) ] ) + abs( e[ offsetE + (j * strideE) ] ) );
		}

		if ( abstol <= ZERO ) {
			atoli = ulp * tnorm;
		} else {
			atoli = abstol;
		}

		if ( irange === 2 ) {
			wl = vl;
			wu = vu;
		} else {
			wl = ZERO;
			wu = ZERO;
		}
	}

	// Find Eigenvalues -- Loop Over Blocks and recompute NWL and NWU
	m = 0;
	iend = 0;
	info = 0;
	nwl = 0;
	nwu = 0;

	mout = MOUT;
	mout[ 0 ] = 0;
	const idumma = IDUMMA;
	idumma[ 0 ] = 0;

	for ( jb = 0; jb < nsp; jb++ ) {
		ioff = iend;
		ibegin = ioff;
		iend = ISPLIT[ offsetISPLIT + (jb * strideISPLIT) ];
		in_ = iend - ioff;

		if ( in_ === 1 ) {
			// Special Case -- IN=1
			if ( irange === 1 || wl >= d[ offsetD + (ibegin * strideD) ] - pivmin ) {
				nwl += 1;
			}
			if ( irange === 1 || wu >= d[ offsetD + (ibegin * strideD) ] - pivmin ) {
				nwu += 1;
			}
			if ( irange === 1 || ( wl < d[ offsetD + (ibegin * strideD) ] - pivmin && wu >= d[ offsetD + (ibegin * strideD) ] - pivmin ) ) {
				w[ offsetW + (m * strideW) ] = d[ offsetD + (ibegin * strideD) ];
				IBLOCK[ offsetIBLOCK + (m * strideIBLOCK) ] = jb + 1;
				m += 1;
			}
		} else {
			// General Case -- IN > 1
			gu = d[ offsetD + (ibegin * strideD) ];
			gl = d[ offsetD + (ibegin * strideD) ];
			tmp1 = ZERO;

			for ( j = ibegin; j < iend - 1; j++ ) {
				tmp2 = abs( e[ offsetE + (j * strideE) ] );
				gu = maxnum( gu, d[ offsetD + (j * strideD) ] + tmp1 + tmp2 );
				gl = minnum( gl, d[ offsetD + (j * strideD) ] - tmp1 - tmp2 );
				tmp1 = tmp2;
			}

			gu = maxnum( gu, d[ offsetD + ((iend - 1) * strideD) ] + tmp1 );
			gl = minnum( gl, d[ offsetD + ((iend - 1) * strideD) ] - tmp1 );
			bnorm = maxnum( abs( gl ), abs( gu ) );
			gl = gl - FUDGE * bnorm * ulp * in_ - FUDGE * pivmin;
			gu = gu + FUDGE * bnorm * ulp * in_ + FUDGE * pivmin;

			if ( abstol <= ZERO ) {
				atoli = ulp * maxnum( abs( gl ), abs( gu ) );
			} else {
				atoli = abstol;
			}

			if ( irange > 1 ) {
				if ( gu < wl ) {
					nwl += in_;
					nwu += in_;
					continue;
				}
				gl = maxnum( gl, wl );
				gu = minnum( gu, wu );
				if ( gl >= gu ) {
					continue;
				}
			}

			// Partition the caller-owned WORK/IWORK for the dlaebz calls to
			// match the reference DSTEBZ layout: E2 occupies WORK[0:N]; AB
			// (in_ x 2 col-major) starts at WORK[N]; C (length in_) at
			// WORK[N+2*in_]; NAB (in_ x 2 col-major) at IWORK[0]. The dlaebz
			// WORK/IWORK scratch (unused while NB = 0) reuses the tails of
			// the output arrays W and IBLOCK, as in the reference. base.js
			// never allocates problem-sized workspace.
			abWork = WORK.subarray( offsetWork + N );
			cWork = WORK.subarray( offsetWork + N + (2 * in_) );
			nabWork = IWORK.subarray( offsetIWork );

			// Set Up Initial Interval
			abWork[ 0 ] = gl;
			abWork[ in_ ] = gu;

			// IJOB=1: count eigenvalues
			iinfo = dlaebz( 1, 0, in_, in_, 1, nb, atoli, rtoli, pivmin, d, strideD, offsetD + (ibegin * strideD), e, strideE, offsetE + (ibegin * strideE), WORK, strideWork, offsetWork + (ibegin * strideWork), idumma, 1, 0, abWork, 1, in_, 0, cWork, 1, 0, mout, nabWork, 1, in_, 0, w, strideW, offsetW + (m * strideW), IBLOCK, strideIBLOCK, offsetIBLOCK + (m * strideIBLOCK) );

			nwl += nabWork[ 0 ];
			nwu += nabWork[ in_ ];
			iwoff = m - nabWork[ 0 ];
			im = mout[ 0 ];

			// Compute Eigenvalues
			itmax = floor( ( log( gu - gl + pivmin ) - log( pivmin ) ) / log( TWO ) ) + 2;
			iinfo = dlaebz( 2, itmax, in_, in_, 1, nb, atoli, rtoli, pivmin, d, strideD, offsetD + (ibegin * strideD), e, strideE, offsetE + (ibegin * strideE), WORK, strideWork, offsetWork + (ibegin * strideWork), idumma, 1, 0, abWork, 1, in_, 0, cWork, 1, 0, mout, nabWork, 1, in_, 0, w, strideW, offsetW + (m * strideW), IBLOCK, strideIBLOCK, offsetIBLOCK + (m * strideIBLOCK) );

			iout = mout[ 0 ];

			// Copy Eigenvalues Into W and IBLOCK
			for ( j = 0; j < iout; j++ ) {
				tmp1 = HALF * ( abWork[ j ] + abWork[ j + in_ ] );

				// Flag non-convergence
				if ( j > iout - 1 - iinfo ) {
					ncnvrg = true;
					ib = -(jb + 1);
				} else {
					ib = jb + 1;
				}
				for ( je = nabWork[ j ] + iwoff;
					je < nabWork[ j + in_ ] + iwoff; je++ ) {
					w[ offsetW + (je * strideW) ] = tmp1;
					IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ] = ib;
				}
			}

			m += im;
		}
	}

	// If range=`'index'`, then (WL,WU) contains eigenvalues NWL+1,...,NWU
	if ( irange === 3 ) {
		im = 0;
		idiscl = il - 1 - nwl;
		idiscu = nwu - iu;

		if ( idiscl > 0 || idiscu > 0 ) {
			for ( je = 0; je < m; je++ ) {
				if ( w[ offsetW + (je * strideW) ] <= wlu && idiscl > 0 ) {
					idiscl -= 1;
				} else if ( w[ offsetW + (je * strideW) ] >= wul && idiscu > 0 ) {
					idiscu -= 1;
				} else {
					w[ offsetW + (im * strideW) ] = w[ offsetW + (je * strideW) ];
					IBLOCK[ offsetIBLOCK + (im * strideIBLOCK) ] = IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ];
					im += 1;
				}
			}
			m = im;
		}
		if ( idiscl > 0 || idiscu > 0 ) {
			if ( idiscl > 0 ) {
				wkill = wu;
				for ( jdisc = 0; jdisc < idiscl; jdisc++ ) {
					iw = -1;
					for ( je = 0; je < m; je++ ) {
						if ( IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ] !== 0 &&
							( w[ offsetW + (je * strideW) ] < wkill || iw === -1 ) ) {
							iw = je;
							wkill = w[ offsetW + (je * strideW) ];
						}
					}
					// The reference writes IBLOCK( 0 ) when no candidate is left (IW = 0); skip it (DIFFERENCES.md).
					if ( iw !== -1 ) {
						IBLOCK[ offsetIBLOCK + (iw * strideIBLOCK) ] = 0;
					}
				}
			}
			if ( idiscu > 0 ) {
				wkill = wl;
				for ( jdisc = 0; jdisc < idiscu; jdisc++ ) {
					iw = -1;
					for ( je = 0; je < m; je++ ) {
						if ( IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ] !== 0 &&
							( w[ offsetW + (je * strideW) ] > wkill || iw === -1 ) ) {
							iw = je;
							wkill = w[ offsetW + (je * strideW) ];
						}
					}
					// The reference writes IBLOCK( 0 ) when no candidate is left (IW = 0); skip it (DIFFERENCES.md).
					if ( iw !== -1 ) {
						IBLOCK[ offsetIBLOCK + (iw * strideIBLOCK) ] = 0;
					}
				}
			}
			im = 0;
			for ( je = 0; je < m; je++ ) {
				if ( IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ] !== 0 ) {
					w[ offsetW + (im * strideW) ] = w[ offsetW + (je * strideW) ];
					IBLOCK[ offsetIBLOCK + (im * strideIBLOCK) ] = IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ];
					im += 1;
				}
			}
			m = im;
		}
		if ( idiscl < 0 || idiscu < 0 ) {
			toofew = true;
		}
	}

	// If ORDER='E', sort eigenvalues from smallest to largest
	if ( iorder === 1 && nsp > 1 ) {
		for ( je = 0; je < m - 1; je++ ) {
			ie = -1;
			tmp1 = w[ offsetW + (je * strideW) ];
			for ( j = je + 1; j < m; j++ ) {
				if ( w[ offsetW + (j * strideW) ] < tmp1 ) {
					ie = j;
					tmp1 = w[ offsetW + (j * strideW) ];
				}
			}

			if ( ie !== -1 ) {
				itmp1 = IBLOCK[ offsetIBLOCK + (ie * strideIBLOCK) ];
				w[ offsetW + (ie * strideW) ] = w[ offsetW + (je * strideW) ];
				IBLOCK[ offsetIBLOCK + (ie * strideIBLOCK) ] = IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ];
				w[ offsetW + (je * strideW) ] = tmp1;
				IBLOCK[ offsetIBLOCK + (je * strideIBLOCK) ] = itmp1;
			}
		}
	}

	M[ 0 ] = m;
	info = 0;
	if ( ncnvrg ) {
		info += 1;
	}
	if ( toofew ) {
		info += 2;
	}
	toZeroBased( m, nsp, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT );
	return info;
}


// EXPORTS //

export default dstebz;
