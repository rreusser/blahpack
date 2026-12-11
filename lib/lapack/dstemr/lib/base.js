/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlae2 from '../../dlae2/lib/base.js';
import dlaev2 from '../../dlaev2/lib/base.js';
import dlanst from '../../dlanst/lib/base.js';
import dlarrc from '../../dlarrc/lib/base.js';
import dlarre from '../../dlarre/lib/base.js';
import dlarrj from '../../dlarrj/lib/base.js';
import dlarrr from '../../dlarrr/lib/base.js';
import dlarrv from '../../dlarrv/lib/base.js';
import dlasrt from '../../dlasrt/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dswap from '../../../blas/dswap/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const FOUR = 4.0;
const MINRGP = 1.0e-3;

const SAFMIN = dlamch( 'safe-minimum' );
const EPS = dlamch( 'precision' );
const SMLNUM = SAFMIN / EPS;
const BIGNUM = ONE / SMLNUM;
const RMIN = Math.sqrt( SMLNUM );
const RMAX = minnum( Math.sqrt( BIGNUM ), ONE / Math.sqrt( Math.sqrt( SAFMIN ) ) );

// Scalar outputs of the callees (module-level, CONVENTIONS X12):
const WL = new Float64Array( 1 );
const WU = new Float64Array( 1 );
const NSPLIT = new Int32Array( 1 );
const PIVMIN = new Float64Array( 1 );
const R1 = new Float64Array( 1 );
const R2 = new Float64Array( 1 );
const CS = new Float64Array( 1 );
const SN = new Float64Array( 1 );
const EIGCNT = new Int32Array( 1 );
const LCNT = new Int32Array( 1 );
const RCNT = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the minimum number of columns of `Z` (the reference's `NZCMIN`, returned in `Z(1,1)` by its `NZC = -1` query): `N` for `range = 'all'`, `iu-il+1` for `'index'`, the number of eigenvalues in `(vl, vu]` for `'value'`, and `0` without eigenvectors.
*
* @private
* @param {string} jobz - `'no-vectors'` or `'compute-vectors'`
* @param {string} range - `'all'`, `'value'` or `'index'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - the `N` diagonal elements of the tridiagonal matrix
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - the `N-1` subdiagonal elements of the tridiagonal matrix
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {number} vl - lower bound of the interval (`range = 'value'`)
* @param {number} vu - upper bound of the interval (`range = 'value'`)
* @param {integer} il - 1-based index of the smallest wanted eigenvalue (`range = 'index'`)
* @param {integer} iu - 1-based index of the largest wanted eigenvalue (`range = 'index'`)
* @returns {NonNegativeInteger} minimum number of columns of `Z`
*/
function computeNzcmin( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu ) {
	if ( jobz === 'compute-vectors' && range === 'all' ) {
		return N;
	}
	if ( jobz === 'compute-vectors' && range === 'value' ) {
		dlarrc( 'tridiagonal', N, vl, vu, d, strideD, offsetD, e, strideE, offsetE, SAFMIN, EIGCNT, LCNT, RCNT );
		return EIGCNT[ 0 ];
	}
	if ( jobz === 'compute-vectors' && range === 'index' ) {
		return iu - il + 1;
	}
	return 0;
}


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm (Multiple Relatively Robust Representations).
*
* ## Notes
*
* -   The index array `ISUPPZ` is 0-based (the reference's is 1-based); the scalars `il` and `iu` stay 1-based, as in the reference.
* -   `m` (number of eigenvalues found) is a length-1 `Int32Array` output; `tryrac` is a length-1 `Uint8Array` input/output flag (nonzero means true).
* -   `nzc = -1` is the reference's `Z`-column query: the routine writes the minimum number of columns of `Z` to the first element of `Z`, the minimum workspace lengths to `WORK[offsetWork]` and `IWORK[offsetIWork]`, and returns.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - `'no-vectors'`: eigenvalues only; `'compute-vectors'`: eigenvalues and eigenvectors
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl, vu]`; `'index'`: the `il`-th through `iu`-th eigenvalues
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - on entry, the `N` diagonal elements of the tridiagonal matrix; overwritten on exit
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - on entry, the `N-1` subdiagonal elements of the tridiagonal matrix in its first `N-1` entries (the `N`-th is workspace); overwritten on exit
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {number} vl - lower bound of the interval to search for eigenvalues (`range = 'value'`)
* @param {number} vu - upper bound of the interval to search for eigenvalues (`range = 'value'`)
* @param {integer} il - 1-based index of the smallest eigenvalue to compute (`range = 'index'`)
* @param {integer} iu - 1-based index of the largest eigenvalue to compute (`range = 'index'`)
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` elements hold the selected eigenvalues in ascending order, length `N`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} Z - output `N`-by-`nzc` matrix: with `jobz = 'compute-vectors'`, its first `m[0]` columns hold the orthonormal eigenvectors; with `nzc = -1`, its first element receives the minimum number of columns
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {integer} nzc - number of columns of `Z` (at least the number of eigenvalues wanted), or `-1` to query it
* @param {Int32Array} ISUPPZ - output (length `2*max(1,m[0])`): support of the eigenvectors, 0-based rows (the reference's are 1-based): eigenvector `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Uint8Array} tryrac - input/output (length-1 array): on entry, nonzero to try to compute the eigenvalues to high relative accuracy when the matrix defines them so; on exit, `0` if the matrix does not define its eigenvalues to high relative accuracy (only for `N > 2`)
* @param {Float64Array} WORK - workspace of length `18*N` with `jobz = 'compute-vectors'`, else `12*N`; on exit, `WORK[offsetWork]` holds that length
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace of length `10*N` with `jobz = 'compute-vectors'`, else `8*N`; on exit, `IWORK[offsetIWork]` holds that length
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code: `0` on success; `10 + |iinfo|` when `dlarre` failed with status `iinfo`; `20 + |iinfo|` when `dlarrv` failed with status `iinfo` (e.g. `22` when `dlarrf` finds no new representation for a cluster)
*
* @example
* import { strided as dstemr } from '@rreusser/blahpack/lapack/dstemr';
*
* var d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0 ] );
* var e = new Float64Array( [ -1.0, -1.0, -1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( 4 );
* var Z = new Float64Array( 16 );
* var ISUPPZ = new Int32Array( 8 );
* var tryrac = new Uint8Array( [ 1 ] );
* var WORK = new Float64Array( 72 );
* var IWORK = new Int32Array( 40 );
*
* var info = dstemr( 'compute-vectors', 'all', 4, d, 1, 0, e, 1, 0, 0.0, 0.0, 0, 0, m, w, 1, 0, Z, 1, 4, 0, 4, ISUPPZ, 1, 0, tryrac, WORK, 1, 0, IWORK, 1, 0 );
* // returns 0
*
* // w => <Float64Array>[ ~0.382, ~1.382, ~2.618, ~3.618 ]
*/
function dstemr( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, nzc, ISUPPZ, strideISUPPZ, offsetISUPPZ, tryrac, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let laeswap;
	let liwmin;
	let wbegin;
	let ibegin;
	let offset;
	let ifirst;
	let thresh;
	let iinfo;
	let lwmin;
	let ilast;
	let rtol1;
	let rtol2;
	let scale;
	let alleig;
	let indeig;
	let valeig;
	let wantz;
	let wend;
	let iend;
	let jblk;
	let nblk;
	let tnrm;
	let itmp;
	let tmp;
	let iil;
	let iiu;
	let inn;
	let jj;
	let i;
	let j;
	let M;

	wantz = ( jobz === 'compute-vectors' );
	alleig = ( range === 'all' );
	valeig = ( range === 'value' );
	indeig = ( range === 'index' );
	laeswap = false;

	if ( wantz ) {
		lwmin = 18 * N;
		liwmin = 10 * N;
	} else {
		lwmin = 12 * N;
		liwmin = 8 * N;
	}

	WL[ 0 ] = ZERO;
	WU[ 0 ] = ZERO;
	iil = 0;
	iiu = 0;
	NSPLIT[ 0 ] = 0;

	if ( valeig ) {
		WL[ 0 ] = vl;
		WU[ 0 ] = vu;
	} else if ( indeig ) {
		iil = il;
		iiu = iu;
	}

	WORK[ offsetWork ] = lwmin;
	IWORK[ offsetIWork ] = liwmin;
	if ( nzc === -1 ) {
		// The reference's Z-column query (ZQUERY): return the minimum number of columns.
		Z[ offsetZ ] = computeNzcmin( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, iil, iiu );
		return 0;
	}

	m[ 0 ] = 0;
	if ( N === 0 ) {
		return 0;
	}

	if ( N === 1 ) {
		if ( alleig || indeig ) {
			m[ 0 ] = 1;
			w[ offsetW ] = d[ offsetD ];
		} else if ( WL[ 0 ] < d[ offsetD ] && WU[ 0 ] >= d[ offsetD ] ) {
			m[ 0 ] = 1;
			w[ offsetW ] = d[ offsetD ];
		}
		if ( wantz ) {
			Z[ offsetZ ] = ONE;
			ISUPPZ[ offsetISUPPZ ] = 0;
			ISUPPZ[ offsetISUPPZ + strideISUPPZ ] = 0;
		}
		return 0;
	}

	if ( N === 2 ) {
		if ( wantz ) {
			dlaev2( d[ offsetD ], e[ offsetE ], d[ offsetD + strideD ], R1, R2, CS, SN );
		} else {
			dlae2( d[ offsetD ], e[ offsetE ], d[ offsetD + strideD ], R1, R2 );
		}
		if ( R1[ 0 ] < R2[ 0 ] ) {
			e[ offsetE + strideE ] = R1[ 0 ];
			R1[ 0 ] = R2[ 0 ];
			R2[ 0 ] = e[ offsetE + strideE ];
			laeswap = true;
		}
		M = 0;
		if ( alleig || ( valeig && R2[ 0 ] > WL[ 0 ] && R2[ 0 ] <= WU[ 0 ] ) || ( indeig && iil === 1 ) ) {
			M += 1;
			w[ offsetW + ( ( M - 1 ) * strideW ) ] = R2[ 0 ];
			if ( wantz ) {
				if ( laeswap ) {
					Z[ offsetZ + ( ( M - 1 ) * strideZ2 ) ] = CS[ 0 ];
					Z[ offsetZ + strideZ1 + ( ( M - 1 ) * strideZ2 ) ] = SN[ 0 ];
				} else {
					Z[ offsetZ + ( ( M - 1 ) * strideZ2 ) ] = -SN[ 0 ];
					Z[ offsetZ + strideZ1 + ( ( M - 1 ) * strideZ2 ) ] = CS[ 0 ];
				}
				setSupport2( SN[ 0 ], CS[ 0 ], ISUPPZ, strideISUPPZ, offsetISUPPZ, M );
			}
		}
		if ( alleig || ( valeig && R1[ 0 ] > WL[ 0 ] && R1[ 0 ] <= WU[ 0 ] ) || ( indeig && iiu === 2 ) ) {
			M += 1;
			w[ offsetW + ( ( M - 1 ) * strideW ) ] = R1[ 0 ];
			if ( wantz ) {
				if ( laeswap ) {
					Z[ offsetZ + ( ( M - 1 ) * strideZ2 ) ] = -SN[ 0 ];
					Z[ offsetZ + strideZ1 + ( ( M - 1 ) * strideZ2 ) ] = CS[ 0 ];
				} else {
					Z[ offsetZ + ( ( M - 1 ) * strideZ2 ) ] = CS[ 0 ];
					Z[ offsetZ + strideZ1 + ( ( M - 1 ) * strideZ2 ) ] = SN[ 0 ];
				}
				setSupport2( SN[ 0 ], CS[ 0 ], ISUPPZ, strideISUPPZ, offsetISUPPZ, M );
			}
		}
		m[ 0 ] = M;
	} else {
		// Workspace partition (1-based positions, as in the reference):
		const sWk = strideWork;
		const sIW = strideIWork;
		const oGRS = offsetWork; // INDGRS = 1
		const oERR = offsetWork + ( 2 * N * sWk ); // INDERR = 2N+1
		const oGP = offsetWork + ( 3 * N * sWk ); // INDGP = 3N+1
		const oDD = offsetWork + ( 4 * N * sWk ); // INDD = 4N+1
		const oE2 = offsetWork + ( 5 * N * sWk ); // INDE2 = 5N+1
		const oWRK = offsetWork + ( 6 * N * sWk ); // INDWRK = 6N+1
		const oSPL = offsetIWork; // IINSPL = 1
		const oBL = offsetIWork + ( N * sIW ); // IINDBL = N+1
		const oIW = offsetIWork + ( 2 * N * sIW ); // IINDW = 2N+1
		const oIWK = offsetIWork + ( 3 * N * sIW ); // IINDWK = 3N+1

		// Scale the matrix to the allowable range, if necessary.
		scale = ONE;
		tnrm = dlanst( 'max', N, d, strideD, offsetD, e, strideE, offsetE );
		if ( tnrm > ZERO && tnrm < RMIN ) {
			scale = RMIN / tnrm;
		} else if ( tnrm > RMAX ) {
			scale = RMAX / tnrm;
		}
		if ( scale !== ONE ) {
			dscal( N, scale, d, strideD, offsetD );
			dscal( N - 1, scale, e, strideE, offsetE );
			tnrm *= scale;
			if ( valeig ) {
				// Scale the eigenvalue interval as well.
				WL[ 0 ] *= scale;
				WU[ 0 ] *= scale;
			}
		}

		// Test whether the matrix warrants the more expensive relative-accuracy approach.
		if ( tryrac[ 0 ] ) {
			iinfo = dlarrr( N, d, strideD, offsetD, e, strideE, offsetE );
		} else {
			iinfo = -1;
		}
		if ( iinfo === 0 ) {
			thresh = EPS;
		} else {
			thresh = -EPS;
			tryrac[ 0 ] = 0;
		}
		if ( tryrac[ 0 ] ) {
			// Copy the original diagonal for the refinement by DLARRJ.
			dcopy( N, d, strideD, offsetD, WORK, sWk, oDD );
		}
		for ( j = 0; j < N - 1; j++ ) {
			tmp = e[ offsetE + ( j * strideE ) ];
			WORK[ oE2 + ( j * sWk ) ] = tmp * tmp;
		}

		// Set the bisection tolerances.
		if ( wantz ) {
			rtol1 = Math.sqrt( EPS );
			rtol2 = maxnum( Math.sqrt( EPS ) * 5.0e-3, FOUR * EPS );
		} else {
			rtol1 = FOUR * EPS;
			rtol2 = FOUR * EPS;
		}

		// Compute the desired eigenvalues of the tridiagonal after splitting into blocks.
		iinfo = dlarre( range, N, WL, WU, iil, iiu, d, strideD, offsetD, e, strideE, offsetE, WORK, sWk, oE2, rtol1, rtol2, thresh, NSPLIT, IWORK, sIW, oSPL, m, w, strideW, offsetW, WORK, sWk, oERR, WORK, sWk, oGP, IWORK, sIW, oBL, IWORK, sIW, oIW, WORK, sWk, oGRS, PIVMIN, WORK, sWk, oWRK, IWORK, sIW, oIWK );
		if ( iinfo !== 0 ) {
			return 10 + Math.abs( iinfo );
		}
		M = m[ 0 ];

		if ( wantz ) {
			// Compute the desired eigenvectors corresponding to the computed eigenvalues.
			iinfo = dlarrv( N, WL[ 0 ], WU[ 0 ], d, strideD, offsetD, e, strideE, offsetE, PIVMIN[ 0 ], IWORK, sIW, oSPL, M, 1, M, MINRGP, rtol1, rtol2, w, strideW, offsetW, WORK, sWk, oERR, WORK, sWk, oGP, IWORK, sIW, oBL, IWORK, sIW, oIW, WORK, sWk, oGRS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, sWk, oWRK, IWORK, sIW, oIWK );
			if ( iinfo !== 0 ) {
				return 20 + Math.abs( iinfo );
			}
		} else {
			// DLARRE computed the eigenvalues of the shifted representations: undo the shift of each block.
			for ( j = 0; j < M; j++ ) {
				itmp = IWORK[ oBL + ( j * sIW ) ];
				w[ offsetW + ( j * strideW ) ] += e[ offsetE + ( IWORK[ oSPL + ( itmp * sIW ) ] * strideE ) ];
			}
		}

		if ( tryrac[ 0 ] ) {
			// Refine the eigenvalues of each block by bisection to high relative accuracy.
			ibegin = 1;
			wbegin = 1;

			// The reference loops to IBLOCK(M), the block of the last eigenvalue. With M = 0 it reads an unset entry; every block then has no eigenvalue and the loop body has no effect, so it is skipped.
			nblk = ( M > 0 ) ? IWORK[ oBL + ( ( M - 1 ) * sIW ) ] + 1 : 0;
			for ( jblk = 1; jblk <= nblk; jblk++ ) {
				iend = IWORK[ oSPL + ( ( jblk - 1 ) * sIW ) ] + 1;
				inn = iend - ibegin + 1;
				wend = wbegin - 1;

				// Find the eigenvalues of block JBLK (IBLOCK is 0-based):
				while ( wend < M && IWORK[ oBL + ( wend * sIW ) ] + 1 === jblk ) {
					wend += 1;
				}
				if ( wend < wbegin ) {
					ibegin = iend + 1;
					continue;
				}
				offset = IWORK[ oIW + ( ( wbegin - 1 ) * sIW ) ];
				ifirst = IWORK[ oIW + ( ( wbegin - 1 ) * sIW ) ] + 1;
				ilast = IWORK[ oIW + ( ( wend - 1 ) * sIW ) ] + 1;
				rtol2 = FOUR * EPS;
				dlarrj( inn, WORK, sWk, oDD + ( ( ibegin - 1 ) * sWk ), WORK, sWk, oE2 + ( ( ibegin - 1 ) * sWk ), ifirst, ilast, rtol2, offset, w, strideW, offsetW + ( ( wbegin - 1 ) * strideW ), WORK, sWk, oERR + ( ( wbegin - 1 ) * sWk ), WORK, sWk, oWRK, IWORK, sIW, oIWK, PIVMIN[ 0 ], tnrm );
				ibegin = iend + 1;
				wbegin = wend + 1;
			}
		}

		// If the matrix was scaled, rescale the eigenvalues.
		if ( scale !== ONE ) {
			dscal( M, ONE / scale, w, strideW, offsetW );
		}
	}

	// If eigenvalues are not in increasing order, sort them, along with the eigenvectors.
	M = m[ 0 ];
	if ( NSPLIT[ 0 ] > 1 || N === 2 ) {
		if ( wantz ) {
			for ( j = 1; j <= M - 1; j++ ) {
				i = 0;
				tmp = w[ offsetW + ( ( j - 1 ) * strideW ) ];
				for ( jj = j + 1; jj <= M; jj++ ) {
					if ( w[ offsetW + ( ( jj - 1 ) * strideW ) ] < tmp ) {
						i = jj;
						tmp = w[ offsetW + ( ( jj - 1 ) * strideW ) ];
					}
				}
				if ( i !== 0 ) {
					w[ offsetW + ( ( i - 1 ) * strideW ) ] = w[ offsetW + ( ( j - 1 ) * strideW ) ];
					w[ offsetW + ( ( j - 1 ) * strideW ) ] = tmp;
					dswap( N, Z, strideZ1, offsetZ + ( ( i - 1 ) * strideZ2 ), Z, strideZ1, offsetZ + ( ( j - 1 ) * strideZ2 ) );
					itmp = ISUPPZ[ offsetISUPPZ + ( ( ( 2 * i ) - 2 ) * strideISUPPZ ) ];
					ISUPPZ[ offsetISUPPZ + ( ( ( 2 * i ) - 2 ) * strideISUPPZ ) ] = ISUPPZ[ offsetISUPPZ + ( ( ( 2 * j ) - 2 ) * strideISUPPZ ) ];
					ISUPPZ[ offsetISUPPZ + ( ( ( 2 * j ) - 2 ) * strideISUPPZ ) ] = itmp;
					itmp = ISUPPZ[ offsetISUPPZ + ( ( ( 2 * i ) - 1 ) * strideISUPPZ ) ];
					ISUPPZ[ offsetISUPPZ + ( ( ( 2 * i ) - 1 ) * strideISUPPZ ) ] = ISUPPZ[ offsetISUPPZ + ( ( ( 2 * j ) - 1 ) * strideISUPPZ ) ];
					ISUPPZ[ offsetISUPPZ + ( ( ( 2 * j ) - 1 ) * strideISUPPZ ) ] = itmp;
				}
			}
		} else {
			// DLASRT fails only on invalid arguments (the reference's INFO = 3), which cannot occur here.
			dlasrt( 'increasing', M, w, strideW, offsetW );
		}
	}
	WORK[ offsetWork ] = lwmin;
	IWORK[ offsetIWork ] = liwmin;
	return 0;
}

/**
* Sets the 0-based support of eigenvector `M` of the 2-by-2 problem from its rotation `(cs, sn)`.
*
* @private
* @param {number} sn - sine of the rotation
* @param {number} cs - cosine of the rotation
* @param {Int32Array} ISUPPZ - support array
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {PositiveInteger} M - 1-based index of the eigenvector
*/
function setSupport2( sn, cs, ISUPPZ, strideISUPPZ, offsetISUPPZ, M ) {
	const i1 = offsetISUPPZ + ( ( ( 2 * M ) - 2 ) * strideISUPPZ );
	const i2 = offsetISUPPZ + ( ( ( 2 * M ) - 1 ) * strideISUPPZ );
	if ( sn === ZERO ) {
		ISUPPZ[ i1 ] = 1;
		ISUPPZ[ i2 ] = 1;
	} else if ( cs === ZERO ) {
		ISUPPZ[ i1 ] = 0;
		ISUPPZ[ i2 ] = 0;
	} else {
		ISUPPZ[ i1 ] = 0;
		ISUPPZ[ i2 ] = 1;
	}
}


// EXPORTS //

export default dstemr;
export { computeNzcmin };
