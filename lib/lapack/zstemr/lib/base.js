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

import { reinterpret, maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlae2 from '../../dlae2/lib/base.js';
import dlaev2 from '../../dlaev2/lib/base.js';
import dlanst from '../../dlanst/lib/base.js';
import dlarrc from '../../dlarrc/lib/base.js';
import dlarre from '../../dlarre/lib/base.js';
import dlarrj from '../../dlarrj/lib/base.js';
import dlarrr from '../../dlarrr/lib/base.js';
import dlasrt from '../../dlasrt/lib/base.js';
import zlarrv from '../../zlarrv/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';


// VARIABLES //

const abs = Math.abs;
const sqrt = Math.sqrt;
const ZERO = 0.0;
const ONE = 1.0;
const FOUR = 4.0;
const MINRGP = 1.0e-3;
const SAFMIN = dlamch( 'safe-minimum' );
const EPS = dlamch( 'precision' );
const SMLNUM = SAFMIN / EPS;
const BIGNUM = ONE / SMLNUM;
const RMIN = sqrt( SMLNUM );
const RMAX = minnum( sqrt( BIGNUM ), ONE / sqrt( sqrt( SAFMIN ) ) );

// Scalar in/out arguments of the callees (S10), reused across calls:
const WL = new Float64Array( 1 );
const WU = new Float64Array( 1 );
const NSPLIT = new Int32Array( 1 );
const PIVMIN = new Float64Array( 1 );
const R1 = new Float64Array( 1 );
const R2 = new Float64Array( 1 );
const CS = new Float64Array( 1 );
const SN = new Float64Array( 1 );
const NZCMIN = new Int32Array( 1 );
const ITMP = new Int32Array( 1 );
const ITMP2 = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the number of columns of `Z` that `zstemr` needs to hold the eigenvectors it computes (the reference's `NZCMIN`): `N` for all eigenvalues, the number of eigenvalues in `(vl, vu]` (counted by `dlarrc`) for a value range, `iu-il+1` for an index range, and `0` when no eigenvectors are wanted.
*
* @private
* @param {string} jobz - `'compute-vectors'` or `'no-vectors'`
* @param {string} range - `'all'`, `'value'` or `'index'`
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - the `N` diagonal elements of `T`
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - the `N-1` subdiagonal elements of `T`
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {number} vl - lower bound of the interval, for `range` `'value'`
* @param {number} vu - upper bound of the interval, for `range` `'value'`
* @param {integer} il - 1-based index of the smallest wanted eigenvalue, for `range` `'index'`
* @param {integer} iu - 1-based index of the largest wanted eigenvalue, for `range` `'index'`
* @returns {NonNegativeInteger} the number of columns needed
*/
function nzcMinimum( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu ) {
	if ( jobz === 'compute-vectors' && range === 'all' ) {
		return N;
	}
	if ( jobz === 'compute-vectors' && range === 'value' ) {
		dlarrc( 'tridiagonal', N, vl, vu, d, strideD, offsetD, e, strideE, offsetE, SAFMIN, NZCMIN, ITMP, ITMP2 );
		return NZCMIN[ 0 ];
	}
	if ( jobz === 'compute-vectors' && range === 'index' ) {
		return iu - il + 1;
	}
	return 0;
}


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a real symmetric tridiagonal matrix using the MRRR algorithm, with the eigenvectors stored in a complex matrix.
*
* ## Notes
*
* -   The eigenvectors of the real symmetric tridiagonal matrix are real; they are stored in the complex `Z` with zero imaginary parts, so that `Z` can be back-transformed by `zunmtr` or `zupmtr`.
* -   `ISUPPZ` holds 0-based rows (the reference stores 1-based rows). The workspace partitions that hold `dlarre`'s `ISPLIT`, `IBLOCK` and `INDEXW` hold 0-based values too; `il` and `iu` stay 1-based.
* -   `nzc = -1` is the reference's query of the number of columns of `Z`: the routine stores it in the real part of `Z[0]` and returns.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - `'no-vectors'`: compute eigenvalues only; `'compute-vectors'`: compute eigenvalues and eigenvectors
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl, vu]`; `'index'`: the `il`-th through `iu`-th eigenvalues
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - on entry, the `N` diagonal elements of the tridiagonal matrix `T`; on exit, overwritten
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - on entry, the `N-1` subdiagonal elements of `T` in elements `0` to `N-2` (element `N-1` need not be set, and is used as workspace); on exit, overwritten
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {number} vl - for `range` `'value'`, the lower bound of the interval to be searched for eigenvalues (`vl < vu`)
* @param {number} vu - for `range` `'value'`, the upper bound of the interval to be searched for eigenvalues (`vl < vu`)
* @param {integer} il - for `range` `'index'`, the 1-based index of the smallest eigenvalue to be returned
* @param {integer} iu - for `range` `'index'`, the 1-based index of the largest eigenvalue to be returned
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` elements hold the selected eigenvalues in ascending order
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Complex128Array} Z - output: for `jobz` `'compute-vectors'`, the first `m[0]` columns hold the orthonormal eigenvectors (column `i` for `w[i]`); for `nzc = -1`, `Z[0]` holds the number of columns needed; not referenced otherwise
* @param {integer} strideZ1 - stride of the first dimension of `Z` (complex elements)
* @param {integer} strideZ2 - stride of the second dimension of `Z` (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `Z` (complex elements)
* @param {integer} nzc - number of eigenvectors `Z` can hold; `-1` for a query of the number needed
* @param {Int32Array} ISUPPZ - output: 0-based support of the eigenvectors: column `i` of `Z` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]` (the reference stores 1-based rows); referenced only for `jobz` `'compute-vectors'`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Uint8Array} tryrac - in/out (length-1 array): nonzero to check whether the matrix defines its eigenvalues to high relative accuracy and, if so, to compute them to that accuracy; set to `0` on exit when it does not
* @param {Float64Array} WORK - workspace of length `18*N` for `jobz` `'compute-vectors'`, `12*N` otherwise; on exit, `WORK[0]` holds that length
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - workspace of length `10*N` for `jobz` `'compute-vectors'`, `8*N` otherwise; on exit, `IWORK[0]` holds that length
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code: `0` on success; `10+|i|` if `dlarre` failed with status `i`; `20+|i|` if `zlarrv` failed with status `i`
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import zstemr from '@rreusser/blahpack/lapack/zstemr';
*
* var d = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
* var e = new Float64Array( [ 1.0, 1.0, 1.0, 0.0 ] );
* var m = new Int32Array( 1 );
* var w = new Float64Array( 4 );
* var Z = new Complex128Array( 16 );
* var ISUPPZ = new Int32Array( 8 );
* var tryrac = new Uint8Array( [ 1 ] );
* var WORK = new Float64Array( 72 );
* var IWORK = new Int32Array( 40 );
*
* var info = zstemr.strided( 'compute-vectors', 'all', 4, d, 1, 0, e, 1, 0, 0.0, 0.0, 0, 0, m, w, 1, 0, Z, 1, 4, 0, 4, ISUPPZ, 1, 0, tryrac, WORK, 1, 0, IWORK, 1, 0 );
* // returns 0
*
* // w => Float64Array( [ ~0.2547, ~1.8227, ~3.1773, ~4.7453 ] )
*/
function zstemr( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, nzc, ISUPPZ, strideISUPPZ, offsetISUPPZ, tryrac, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let laeswap, nzcmin, thresh, ibegin, wbegin, nsplit, liwmin, offset;
	let ifirst, ilast, lwmin, rtol1, rtol2, iinfo, scale, wend, iend;
	let nblk, tnrm, jblk, itmp, tmp, iil, iiu, IN, r1, r2;
	let iz, M, i, j, jj;

	const wantz = ( jobz === 'compute-vectors' );
	const alleig = ( range === 'all' );
	const valeig = ( range === 'value' );
	const indeig = ( range === 'index' );
	const zquery = ( nzc === -1 );

	// 1-based base pointers: X(i) is X[ bX + i*strideX ]
	const bD = offsetD - strideD;
	const bE = offsetE - strideE;
	const bW = offsetW - strideW;
	const bIS = offsetISUPPZ - strideISUPPZ;
	const Zv = reinterpret( Z, 0 );
	const sZ1 = strideZ1 * 2;
	const sZ2 = strideZ2 * 2;
	const bZ = ( offsetZ * 2 ) - sZ1 - sZ2;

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
	nsplit = 0;

	if ( valeig ) {
		// We do not reference VL, VU in the cases RANGE = 'I','A'. The interval (WL, WU] contains all the wanted eigenvalues.
		WL[ 0 ] = vl;
		WU[ 0 ] = vu;
	} else if ( indeig ) {
		// We do not reference IL, IU in the cases RANGE = 'V','A'
		iil = il;
		iiu = iu;
	}

	// The reference writes WORK(1) = LWMIN = 0 at N = 0 too, where a JS caller need not provide any workspace (W3); the JS writes only into workspace it requires.
	if ( N > 0 ) {
		WORK[ offsetWork ] = lwmin;
		IWORK[ offsetIWork ] = liwmin;
	}

	// The argument checks (INFO = -14 included: `nzc` below the number of columns needed) are made by the public entry points.
	if ( zquery ) {
		nzcmin = nzcMinimum( jobz, range, N, d, strideD, offsetD, e, strideE, offsetE, vl, vu, il, iu );
		Zv[ bZ + sZ1 + sZ2 ] = nzcmin;
		Zv[ bZ + sZ1 + sZ2 + 1 ] = ZERO;
		return 0;
	}

	M = 0;
	m[ 0 ] = 0;

	// Quick return if possible
	if ( N === 0 ) {
		return 0;
	}

	if ( N === 1 ) {
		if ( alleig || indeig ) {
			M = 1;
			w[ bW + strideW ] = d[ bD + strideD ];
		} else if ( WL[ 0 ] < d[ bD + strideD ] && WU[ 0 ] >= d[ bD + strideD ] ) {
			M = 1;
			w[ bW + strideW ] = d[ bD + strideD ];
		}
		m[ 0 ] = M;
		if ( wantz ) {
			Zv[ bZ + sZ1 + sZ2 ] = ONE;
			Zv[ bZ + sZ1 + sZ2 + 1 ] = ZERO;
			ISUPPZ[ bIS + strideISUPPZ ] = 0;
			ISUPPZ[ bIS + ( 2 * strideISUPPZ ) ] = 0;
		}
		return 0;
	}

	if ( N === 2 ) {
		// The test for WANTZ.AND.(.NOT.ZQUERY) is not needed: the query has returned.
		if ( wantz ) {
			dlaev2( d[ bD + strideD ], e[ bE + strideE ], d[ bD + ( 2 * strideD ) ], R1, R2, CS, SN );
		} else {
			dlae2( d[ bD + strideD ], e[ bE + strideE ], d[ bD + ( 2 * strideD ) ], R1, R2 );
		}
		r1 = R1[ 0 ];
		r2 = R2[ 0 ];

		// D/S/LAE2 and D/S/LAEV2 outputs satisfy |R1| >= |R2|. However, the following code requires R1 >= R2. Hence, we correct the order of R1, R2, CS, SN if R1 < R2 before further processing.
		if ( r1 < r2 ) {
			e[ bE + ( 2 * strideE ) ] = r1;
			r1 = r2;
			r2 = e[ bE + ( 2 * strideE ) ];
			laeswap = true;
		}
		if ( alleig || ( valeig && r2 > WL[ 0 ] && r2 <= WU[ 0 ] ) || ( indeig && iil === 1 ) ) {
			M += 1;
			w[ bW + ( M * strideW ) ] = r2;
			if ( wantz ) {
				iz = bZ + sZ1 + ( M * sZ2 );
				if ( laeswap ) {
					Zv[ iz ] = CS[ 0 ];
					Zv[ iz + 1 ] = ZERO;
					Zv[ iz + sZ1 ] = SN[ 0 ];
					Zv[ iz + sZ1 + 1 ] = ZERO;
				} else {
					Zv[ iz ] = -SN[ 0 ];
					Zv[ iz + 1 ] = ZERO;
					Zv[ iz + sZ1 ] = CS[ 0 ];
					Zv[ iz + sZ1 + 1 ] = ZERO;
				}
				// Note: At most one of SN and CS can be zero.
				if ( SN[ 0 ] !== ZERO ) {
					if ( CS[ 0 ] !== ZERO ) {
						ISUPPZ[ bIS + ( ( ( 2 * M ) - 1 ) * strideISUPPZ ) ] = 0;
						ISUPPZ[ bIS + ( 2 * M * strideISUPPZ ) ] = 1;
					} else {
						ISUPPZ[ bIS + ( ( ( 2 * M ) - 1 ) * strideISUPPZ ) ] = 0;
						ISUPPZ[ bIS + ( 2 * M * strideISUPPZ ) ] = 0;
					}
				} else {
					ISUPPZ[ bIS + ( ( ( 2 * M ) - 1 ) * strideISUPPZ ) ] = 1;
					ISUPPZ[ bIS + ( 2 * M * strideISUPPZ ) ] = 1;
				}
			}
		}
		if ( alleig || ( valeig && r1 > WL[ 0 ] && r1 <= WU[ 0 ] ) || ( indeig && iiu === 2 ) ) {
			M += 1;
			w[ bW + ( M * strideW ) ] = r1;
			if ( wantz ) {
				iz = bZ + sZ1 + ( M * sZ2 );
				if ( laeswap ) {
					Zv[ iz ] = -SN[ 0 ];
					Zv[ iz + 1 ] = ZERO;
					Zv[ iz + sZ1 ] = CS[ 0 ];
					Zv[ iz + sZ1 + 1 ] = ZERO;
				} else {
					Zv[ iz ] = CS[ 0 ];
					Zv[ iz + 1 ] = ZERO;
					Zv[ iz + sZ1 ] = SN[ 0 ];
					Zv[ iz + sZ1 + 1 ] = ZERO;
				}
				// Note: At most one of SN and CS can be zero.
				if ( SN[ 0 ] !== ZERO ) {
					if ( CS[ 0 ] !== ZERO ) {
						ISUPPZ[ bIS + ( ( ( 2 * M ) - 1 ) * strideISUPPZ ) ] = 0;
						ISUPPZ[ bIS + ( 2 * M * strideISUPPZ ) ] = 1;
					} else {
						ISUPPZ[ bIS + ( ( ( 2 * M ) - 1 ) * strideISUPPZ ) ] = 0;
						ISUPPZ[ bIS + ( 2 * M * strideISUPPZ ) ] = 0;
					}
				} else {
					ISUPPZ[ bIS + ( ( ( 2 * M ) - 1 ) * strideISUPPZ ) ] = 1;
					ISUPPZ[ bIS + ( 2 * M * strideISUPPZ ) ] = 1;
				}
			}
		}
		m[ 0 ] = M;
	} else {
		// Continue with general N

		// Workspace partition (0-based element indices from offsetWork / offsetIWork):
		const sWk = strideWork;
		const sIWk = strideIWork;
		const indgrs = offsetWork;
		const inderr = offsetWork + ( 2 * N * sWk );
		const indgp = offsetWork + ( 3 * N * sWk );
		const indd = offsetWork + ( 4 * N * sWk );
		const inde2 = offsetWork + ( 5 * N * sWk );
		const indwrk = offsetWork + ( 6 * N * sWk );
		const iinspl = offsetIWork;
		const iindbl = offsetIWork + ( N * sIWk );
		const iindw = offsetIWork + ( 2 * N * sIWk );
		const iindwk = offsetIWork + ( 3 * N * sIWk );

		// Scale matrix to allowable range, if necessary. The allowable range is related to the PIVMIN parameter; see the comments in DLARRD. The preference for scaling small values up is heuristic; we expect users' matrices not to be close to the RMAX threshold.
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
				// If eigenvalues in interval have to be found, scale (WL, WU] accordingly
				WL[ 0 ] *= scale;
				WU[ 0 ] *= scale;
			}
		}

		// Compute the desired eigenvalues of the tridiagonal after splitting into smaller subblocks if the corresponding off-diagonal elements are small. THRESH is the splitting parameter for DLARRE. A negative THRESH forces the old splitting criterion based on the size of the off-diagonal. A positive THRESH switches to splitting which preserves relative accuracy.
		if ( tryrac[ 0 ] ) {
			// Test whether the matrix warrants the more expensive relative approach.
			iinfo = dlarrr( N, d, strideD, offsetD, e, strideE, offsetE );
		} else {
			// The user does not care about relative accurately eigenvalues
			iinfo = -1;
		}
		// Set the splitting criterion
		if ( iinfo === 0 ) {
			thresh = EPS;
		} else {
			thresh = -EPS;
			// Relative accuracy is desired but T does not guarantee it
			tryrac[ 0 ] = 0;
		}

		if ( tryrac[ 0 ] ) {
			// Copy original diagonal, needed to guarantee relative accuracy
			dcopy( N, d, strideD, offsetD, WORK, sWk, indd );
		}
		// Store the squares of the offdiagonal values of T
		for ( j = 1; j <= N - 1; j++ ) {
			WORK[ inde2 + ( ( j - 1 ) * sWk ) ] = e[ bE + ( j * strideE ) ] * e[ bE + ( j * strideE ) ];
		}

		// Set the tolerance parameters for bisection
		if ( wantz ) {
			// DLARRE computes the eigenvalues to less than full precision. ZLARRV will refine the eigenvalue approximations, and we only need less accurate initial bisection in DLARRE.
			rtol1 = sqrt( EPS );
			rtol2 = maxnum( sqrt( EPS ) * 5.0e-3, FOUR * EPS );
		} else {
			// DLARRE computes the eigenvalues to full precision.
			rtol1 = FOUR * EPS;
			rtol2 = FOUR * EPS;
		}
		iinfo = dlarre( range, N, WL, WU, iil, iiu, d, strideD, offsetD, e, strideE, offsetE, WORK, sWk, inde2, rtol1, rtol2, thresh, NSPLIT, IWORK, sIWk, iinspl, m, w, strideW, offsetW, WORK, sWk, inderr, WORK, sWk, indgp, IWORK, sIWk, iindbl, IWORK, sIWk, iindw, WORK, sWk, indgrs, PIVMIN, WORK, sWk, indwrk, IWORK, sIWk, iindwk );
		if ( iinfo !== 0 ) {
			return 10 + abs( iinfo );
		}
		nsplit = NSPLIT[ 0 ];
		M = m[ 0 ];
		// Note that if RANGE .NE. 'V', DLARRE computes bounds on the desired part of the spectrum. All desired eigenvalues are contained in (WL,WU]

		if ( wantz ) {
			// Compute the desired eigenvectors corresponding to the computed eigenvalues
			iinfo = zlarrv( N, WL[ 0 ], WU[ 0 ], d, strideD, offsetD, e, strideE, offsetE, PIVMIN[ 0 ], IWORK, sIWk, iinspl, M, 1, M, MINRGP, rtol1, rtol2, w, strideW, offsetW, WORK, sWk, inderr, WORK, sWk, indgp, IWORK, sIWk, iindbl, IWORK, sIWk, iindw, WORK, sWk, indgrs, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, sWk, indwrk, IWORK, sIWk, iindwk );
			if ( iinfo !== 0 ) {
				return 20 + abs( iinfo );
			}
		} else {
			// DLARRE computes eigenvalues of the (shifted) root representation. ZLARRV returns the eigenvalues of the unshifted matrix. However, if the eigenvectors are not desired by the user, we need to apply the corresponding shifts from DLARRE to obtain the eigenvalues of the original matrix.
			for ( j = 1; j <= M; j++ ) {
				itmp = IWORK[ iindbl + ( ( j - 1 ) * sIWk ) ];
				w[ bW + ( j * strideW ) ] += e[ offsetE + ( IWORK[ iinspl + ( itmp * sIWk ) ] * strideE ) ];
			}
		}

		if ( tryrac[ 0 ] ) {
			// Refine computed eigenvalues so that they are relatively accurate with respect to the original matrix T.
			ibegin = 1;
			wbegin = 1;

			// IBLOCK(M) is the number of the last block with an eigenvalue. With M = 0 the reference reads IWORK(IINDBL-1) instead, and runs a loop whose every iteration only advances IBEGIN; no iteration is the same.
			nblk = ( M > 0 ) ? IWORK[ iindbl + ( ( M - 1 ) * sIWk ) ] + 1 : 0;
			for ( jblk = 1; jblk <= nblk; jblk++ ) {
				iend = IWORK[ iinspl + ( ( jblk - 1 ) * sIWk ) ] + 1;
				IN = iend - ibegin + 1;
				wend = wbegin - 1;
				while ( wend < M && IWORK[ iindbl + ( wend * sIWk ) ] === jblk - 1 ) {
					wend += 1;
				}
				if ( wend < wbegin ) {
					ibegin = iend + 1;
					continue;
				}
				offset = IWORK[ iindw + ( ( wbegin - 1 ) * sIWk ) ];
				ifirst = IWORK[ iindw + ( ( wbegin - 1 ) * sIWk ) ] + 1;
				ilast = IWORK[ iindw + ( ( wend - 1 ) * sIWk ) ] + 1;
				rtol2 = FOUR * EPS;
				dlarrj( IN, WORK, sWk, indd + ( ( ibegin - 1 ) * sWk ), WORK, sWk, inde2 + ( ( ibegin - 1 ) * sWk ), ifirst, ilast, rtol2, offset, w, strideW, bW + ( wbegin * strideW ), WORK, sWk, inderr + ( ( wbegin - 1 ) * sWk ), WORK, sWk, indwrk, IWORK, sIWk, iindwk, PIVMIN[ 0 ], tnrm );
				ibegin = iend + 1;
				wbegin = wend + 1;
			}
		}

		// If matrix was scaled, then rescale eigenvalues appropriately.
		if ( scale !== ONE ) {
			dscal( M, ONE / scale, w, strideW, offsetW );
		}
	}

	// If eigenvalues are not in increasing order, then sort them, possibly along with eigenvectors.
	if ( nsplit > 1 || N === 2 ) {
		if ( wantz ) {
			for ( j = 1; j <= M - 1; j++ ) {
				i = 0;
				tmp = w[ bW + ( j * strideW ) ];
				for ( jj = j + 1; jj <= M; jj++ ) {
					if ( w[ bW + ( jj * strideW ) ] < tmp ) {
						i = jj;
						tmp = w[ bW + ( jj * strideW ) ];
					}
				}
				if ( i !== 0 ) {
					w[ bW + ( i * strideW ) ] = w[ bW + ( j * strideW ) ];
					w[ bW + ( j * strideW ) ] = tmp;
					zswap( N, Z, strideZ1, offsetZ + ( ( i - 1 ) * strideZ2 ), Z, strideZ1, offsetZ + ( ( j - 1 ) * strideZ2 ) );
					itmp = ISUPPZ[ bIS + ( ( ( 2 * i ) - 1 ) * strideISUPPZ ) ];
					ISUPPZ[ bIS + ( ( ( 2 * i ) - 1 ) * strideISUPPZ ) ] = ISUPPZ[ bIS + ( ( ( 2 * j ) - 1 ) * strideISUPPZ ) ];
					ISUPPZ[ bIS + ( ( ( 2 * j ) - 1 ) * strideISUPPZ ) ] = itmp;
					itmp = ISUPPZ[ bIS + ( 2 * i * strideISUPPZ ) ];
					ISUPPZ[ bIS + ( 2 * i * strideISUPPZ ) ] = ISUPPZ[ bIS + ( 2 * j * strideISUPPZ ) ];
					ISUPPZ[ bIS + ( 2 * j * strideISUPPZ ) ] = itmp;
				}
			}
		} else {
			// `dlasrt` fails only on an invalid argument, which it never gets here: the reference's INFO = 3 is unreachable.
			dlasrt( 'increasing', M, w, strideW, offsetW );
		}
	}

	WORK[ offsetWork ] = lwmin;
	IWORK[ offsetIWork ] = liwmin;
	return 0;
}


// EXPORTS //

export default zstemr;
export { nzcMinimum };
