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

import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import zlanhe from '../../zlanhe/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zhetrd from '../../zhetrd/lib/base.js';
import zungtr from '../../zungtr/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zsteqr from '../../zsteqr/lib/base.js';
import dsterf from '../../dsterf/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dstebz from '../../dstebz/lib/base.js';
import zstein from '../../zstein/lib/base.js';
import zunmtr from '../../zunmtr/lib/base.js';
import zswap from '../../../blas/zswap/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import { minnum } from '../../../util.js';


// VARIABLES //

const sqrt = Math.sqrt;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const MOUT = new Int32Array( 1 );
const NSPLIT = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length (LWKOPT, its workspace query): `1` if `N <= 1`, else `max( 1, (NB+1)*N )` elements, with `NB` the larger of the ZHETRD and ZUNMTR block sizes.
*
* @private
* @param {string} uplo - specifies whether the upper or lower triangle of `A` is stored
* @param {NonNegativeInteger} N - order of the matrix `A`
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( uplo, N ) {
	if ( N <= 1 ) {
		return 1;
	}
	const opts = uplo.charAt( 0 ).toUpperCase();
	let nb = ilaenv( 1, 'ZHETRD', opts, N, -1, -1, -1 );
	nb = Math.max( nb, ilaenv( 1, 'ZUNMTR', opts, N, -1, -1, -1 ) );
	return Math.max( 1, ( nb + 1 ) * N );
}


// MAIN //

/**
* Computes selected eigenvalues and, optionally, eigenvectors of a complex.
* Hermitian matrix A.
*
* Eigenvalues and eigenvectors can be selected by specifying a range of values
* (RANGE='value') or a range of indices (RANGE='index') for the desired
* eigenvalues.
*
* Algorithm:
* 1. Scale the matrix if the norm is outside safe range
* 2. Reduce to tridiagonal form via zhetrd
* 3. If computing all eigenvalues with abstol <= 0:
*    - JOBZ='no-vectors': dsterf for eigenvalues only
*    - JOBZ='compute-vectors': zungtr + zsteqr for eigenvalues+eigenvectors
* 4. Otherwise (selective):
*    - dstebz for selected eigenvalues by bisection
*    - zstein for eigenvectors by inverse iteration (if JOBZ='compute-vectors')
*    - zunmtr to transform back to original space
* 5. Sort eigenvalues and eigenvectors, undo scaling
*
* M is an output parameter indicating the number of eigenvalues found.
* It is returned via the out object: out.M.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobz - 'no-vectors' or 'compute-vectors'
* @param {('all'|'value'|'index')} range - 'all', 'value', or 'index'
* @param {MatrixTriangle} uplo - 'upper' or 'lower'
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} A - input/output Hermitian matrix
* @param {integer} strideA1 - stride of the first dimension of A (complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {number} vl - lower bound of eigenvalue interval (RANGE='value')
* @param {number} vu - upper bound of eigenvalue interval (RANGE='value')
* @param {integer} il - index of smallest eigenvalue to compute (0-based, RANGE='index')
* @param {integer} iu - index of largest eigenvalue to compute (0-based, RANGE='index')
* @param {number} abstol - absolute tolerance for eigenvalues
* @param {Int32Array} m - output (length-1 array): the total number of eigenvalues found
* @param {Float64Array} w - output array for eigenvalues (length N)
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - starting index for w
* @param {Complex128Array} Z - output eigenvector matrix (N x N)
* @param {integer} strideZ1 - stride of first dimension of Z (complex elements)
* @param {integer} strideZ2 - stride of second dimension of Z (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for Z (complex elements)
* @param {Complex128Array} WORK - complex workspace (length at least the reference's minimum, `1` when `N <= 1` and `2*N` otherwise; `(NB+1)*N`, with `NB` the ZHETRD block size from `ilaenv`, is optimal)
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace (length at least `7*N`, the reference's declared extent)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @param {Int32Array} IWORK - integer workspace (length at least `5*N`, the reference's declared extent)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @param {Int32Array} IFAIL - output (if `jobz` computes vectors): 0-based indices of the eigenvectors that failed to converge, in the first `info` entries when `0 < info <= N`; -1 elsewhere in the first M entries (or all N when every eigenvalue is found by the QL/QR path), where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for IFAIL
* @param {NonNegativeInteger} offsetIFAIL - starting index for IFAIL
* @returns {integer} status code (0 = success)
*/
function zheevx( jobz, range, uplo, N, A, strideA1, strideA2, offsetA, vl, vu, il, iu, abstol, m, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) {
	let iscale, abstll, sigma, info, imax, Av, oA;

	// Workspace partitions
	let indee;

	// Dstebz outputs
	let Mout, nsplit, indibl = NaN, indisp, indiwk;
	/** @type {('block'|'entire')} */
	let order;

	// Sorting variables
	let itmp1, tmp1;

	// Loop variables
	let i, j, jj, M;

	// Flag for fast path
	let test;

	/* @complex-arrays A, Z, WORK */

	const wantz = ( jobz === 'compute-vectors' );
	const alleig = ( range === 'all' );
	const valeig = ( range === 'value' );
	const indeig = ( range === 'index' );
	const lower = ( uplo === 'lower' );

	info = 0;
	M = 0;

	// Quick return if possible
	if ( N === 0 ) {
		m[ 0 ] = 0;
		return 0;
	}

	if ( N === 1 ) {
		Av = reinterpret( A, 0 );
		oA = offsetA * 2;
		if ( alleig || indeig ) {
			M = 1;
			w[ offsetW ] = Av[ oA ];
		} else if ( valeig ) {
			if ( vl < Av[ oA ] && vu >= Av[ oA ] ) {
				M = 1;
				w[ offsetW ] = Av[ oA ];
			}
		}
		if ( wantz && M === 1 ) {
			const Zv = reinterpret( Z, 0 );
			Zv[ offsetZ * 2 ] = 1.0;
			Zv[ ( offsetZ * 2 ) + 1 ] = 0.0;
		}
		m[ 0 ] = M;
		return 0;
	}

	// Get machine constants
	const safmin = dlamch( 'safe-minimum' );
	const eps = dlamch( 'precision' );
	const smlnum = safmin / eps;
	const bignum = 1.0 / smlnum;
	const rmin = sqrt( smlnum );
	const rmax = minnum( sqrt( bignum ), 1.0 / sqrt( sqrt( safmin ) ) );

	// Scale matrix to allowable range, if necessary
	iscale = 0;
	abstll = abstol;
	let vll = vl;
	let vuu = vu;

	const anrm = zlanhe( 'max', uplo, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, offsetRWork );
	sigma = 1.0;
	if ( anrm > 0.0 && anrm < rmin ) {
		iscale = 1;
		sigma = rmin / anrm;
	} else if ( anrm > rmax ) {
		iscale = 1;
		sigma = rmax / anrm;
	}

	if ( iscale === 1 ) {
		if ( lower ) {
			for ( j = 0; j < N; j++ ) {
				zdscal( N - j, sigma, A, strideA1, offsetA + ( j * strideA1 ) + ( j * strideA2 ) );
			}
		} else {
			for ( j = 0; j < N; j++ ) {
				zdscal( j + 1, sigma, A, strideA1, offsetA + ( j * strideA2 ) );
			}
		}
		if ( abstol > 0.0 ) {
			abstll = abstol * sigma;
		}
		if ( valeig ) {
			vll = vl * sigma;
			vuu = vu * sigma;
		}
	}

	// Partition real workspace RWORK:
	// INDD: diagonal (length N), INDE: off-diagonal (length N), INDRWK: scratch
	const indd = offsetRWork;
	const inde = indd + N;
	const indrwk = inde + N;

	// Partition complex workspace WORK:

	// INDTAU: TAU (length N), INDWRK: scratch
	const indtau = offsetWork;
	const indwrk = offsetWork + ( N * strideWork );

	// Reduce to tridiagonal form
	zhetrd( uplo, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, indd, RWORK, strideRWork, inde, WORK, strideWork, indtau, WORK, strideWork, indwrk );

	// Determine if we can use the fast path

	// Fast path: computing all eigenvalues with abstol <= 0
	test = false;
	if ( indeig ) {
		if ( il === 0 && iu === N - 1 ) {
			test = true;
		}
	}

	if ( ( alleig || test ) && abstol <= 0.0 ) {
		dcopy( N, RWORK, strideRWork, indd, w, strideW, offsetW );
		indee = indrwk + ( 2 * N );

		if ( !wantz ) {
			dcopy( N - 1, RWORK, strideRWork, inde, RWORK, strideRWork, indee );
			info = dsterf( N, w, strideW, offsetW, RWORK, strideRWork, indee );
		} else {
			zlacpy( 'all', N, N, A, strideA1, strideA2, offsetA, Z, strideZ1, strideZ2, offsetZ );
			zungtr( uplo, N, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indtau, WORK, strideWork, indwrk );
			dcopy( N - 1, RWORK, strideRWork, inde, RWORK, strideRWork, indee );
			info = zsteqr( 'update', N, w, strideW, offsetW, RWORK, strideRWork, indee, Z, strideZ1, strideZ2, offsetZ, RWORK, strideRWork, indrwk );
			if ( info === 0 ) {
				for ( i = 0; i < N; i++ ) {
					IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ] = -1; // -1 = none (reference: 0)
				}
			}
		}

		if ( info === 0 ) {
			M = N;
		} else {
			// If zsteqr/dsterf failed, fall through to dstebz path
			info = 0;
			M = 0; // Will be set by dstebz
		}
	}

	// If we haven't found eigenvalues yet (selective or fast path failed), use dstebz
	if ( M === 0 && info === 0 ) {
		if ( wantz ) {
			order = 'block';
		} else {
			order = 'entire';
		}

		// Integer workspace for dstebz
		indibl = offsetIWork;
		indisp = indibl + N;
		indiwk = indisp + N;

		// Allocate M and nsplit as arrays for dstebz output
		Mout = MOUT;
		Mout[ 0 ] = 0;
		nsplit = NSPLIT;
		nsplit[ 0 ] = 0;

		info = dstebz( range, order, N, vll, vuu, il, iu, abstll,
			RWORK, strideRWork, indd,
			RWORK, strideRWork, inde,
			Mout, nsplit,
			w, strideW, offsetW,
			IWORK, strideIWork, indibl,
			IWORK, strideIWork, indisp,
			RWORK, strideRWork, indrwk,
			IWORK, strideIWork, indiwk
		);

		M = Mout[ 0 ];

		if ( wantz && M > 0 ) {
			info = zstein( N, RWORK, strideRWork, indd, RWORK, strideRWork, inde,
				M, w, strideW, offsetW,
				IWORK, strideIWork, indibl,
				IWORK, strideIWork, indisp,
				Z, strideZ1, strideZ2, offsetZ,
				RWORK, strideRWork, indrwk,
				IWORK, strideIWork, indiwk,
				IFAIL, strideIFAIL, offsetIFAIL
			);

			// Transform eigenvectors back to original space
			zunmtr( 'left', uplo, 'no-transpose', N, M,
				A, strideA1, strideA2, offsetA,
				WORK, strideWork, indtau,
				Z, strideZ1, strideZ2, offsetZ,
				WORK, strideWork, indwrk
			);
		}
	}

	// If matrix was scaled, rescale eigenvalues
	if ( iscale === 1 ) {
		if ( info === 0 ) {
			imax = M;
		} else {
			imax = info - 1;
		}
		dscal( imax, 1.0 / sigma, w, strideW, offsetW );
	}

	// Sort eigenvalues and eigenvectors by eigenvalue (ascending)
	if ( wantz ) {
		for ( j = 0; j < M - 1; j++ ) {
			i = -1;
			tmp1 = w[ offsetW + ( j * strideW ) ];
			for ( jj = j + 1; jj < M; jj++ ) {
				if ( w[ offsetW + ( jj * strideW ) ] < tmp1 ) {
					i = jj;
					tmp1 = w[ offsetW + ( jj * strideW ) ];
				}
			}

			if ( i >= 0 ) {
				itmp1 = IWORK[ indibl + i ];
				w[ offsetW + ( i * strideW ) ] = w[ offsetW + ( j * strideW ) ];
				IWORK[ indibl + i ] = IWORK[ indibl + j ];
				w[ offsetW + ( j * strideW ) ] = tmp1;
				IWORK[ indibl + j ] = itmp1;
				zswap( N, Z, strideZ1, offsetZ + ( i * strideZ2 ), Z, strideZ1, offsetZ + ( j * strideZ2 ) );
				if ( info !== 0 ) {
					itmp1 = IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ];
					IFAIL[ offsetIFAIL + ( i * strideIFAIL ) ] = IFAIL[ offsetIFAIL + ( j * strideIFAIL ) ];
					IFAIL[ offsetIFAIL + ( j * strideIFAIL ) ] = itmp1;
				}
			}
		}
	}

	m[ 0 ] = M;
	return info;
}


// EXPORTS //

export default zheevx;
export { computeOptimalWorkSize };
