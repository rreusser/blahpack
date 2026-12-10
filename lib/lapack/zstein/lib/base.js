/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, no-var, max-lines, max-depth */

// MODULES //

import { maxnum, reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlarnv from '../../dlarnv/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import dnrm2 from '../../../blas/dnrm2/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import dlagtf from '../../dlagtf/lib/base.js';
import dlagts from '../../dlagts/lib/base.js';


// VARIABLES //

const MAXITS = 5;
const EXTRA = 2;
const ODM3 = 1.0e-3;
const ODM1 = 1.0e-1;
const TEN = 10.0;
const EPS = dlamch( 'precision' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const TOL_OUT = new Float64Array( 1 );

// Seed for dlarnv, reused across calls: reset to 1, 1, 1, 1 on every call (dlarnv advances it)
const ISEED = new Int32Array( 4 );


// MAIN //

/**
* Computes the eigenvectors of a real symmetric tridiagonal matrix T
* corresponding to specified eigenvalues, using inverse iteration.
* The output is stored in a complex array (imaginary parts are zero).
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} d - diagonal elements of T, length N
* @param {integer} strideD - stride for d
* @param {NonNegativeInteger} offsetD - offset for d
* @param {Float64Array} e - subdiagonal elements of T, length N-1
* @param {integer} strideE - stride for e
* @param {NonNegativeInteger} offsetE - offset for e
* @param {NonNegativeInteger} M - number of eigenvectors to compute
* @param {Float64Array} w - eigenvalues (first M elements), grouped by block
* @param {integer} strideW - stride for w
* @param {NonNegativeInteger} offsetW - offset for w
* @param {Int32Array} IBLOCK - 0-based block number of each eigenvalue (`dstebz` output; the reference's values are 1-based), nondecreasing; a negative value `~b` (an eigenvalue of block `b` that `dstebz` did not converge) matches no block
* @param {integer} strideIBLOCK - stride for IBLOCK
* @param {NonNegativeInteger} offsetIBLOCK - offset for IBLOCK
* @param {Int32Array} ISPLIT - 0-based index of the last row of each block (`dstebz` output; the reference's values are 1-based)
* @param {integer} strideISPLIT - stride for ISPLIT
* @param {NonNegativeInteger} offsetISPLIT - offset for ISPLIT
* @param {Complex128Array} Z - output eigenvectors (N x M column-major), strides in complex elements
* @param {integer} strideZ1 - first dimension stride for Z (complex elements)
* @param {integer} strideZ2 - second dimension stride for Z (complex elements)
* @param {NonNegativeInteger} offsetZ - offset for Z (complex elements)
* @param {Float64Array} WORK - workspace of length 5*N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - offset for WORK
* @param {Int32Array} IWORK - integer workspace of length N
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - offset for IWORK
* @param {Int32Array} IFAIL - output: the first `info` entries are the 0-based indices of the eigenvectors that failed to converge; every other entry of the first M is -1 where the reference stores 0 ('none')
* @param {integer} strideIFAIL - stride for IFAIL
* @param {NonNegativeInteger} offsetIFAIL - offset for IFAIL
* @returns {integer} info: 0 = success, >0 = number of non-converged eigenvectors
*/
function zstein( N, d, strideD, offsetD, e, strideE, offsetE, M, w, strideW, offsetW, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) { // eslint-disable-line max-len, max-params
	const tolOut = TOL_OUT;
	let nrmchk, dtpcrt = NaN, onenrm = NaN, blksiz = NaN, pertol, gpind = NaN, ortol = NaN, jblk, jmax, info;
	let nblk, eps1, its, scl, sep, tol, nrm, xjm, ztr = NaN, xj, b1 = NaN, bn, j1, jr = NaN, j = NaN, i = NaN;
	xjm = 0.0; // Assigned before every read (jblk > 1); initialized so the type checker can see it

	// Reinterpret Complex128Array to Float64Array for element access
	const zv = reinterpret( Z, 0 );
	const sz1 = strideZ1 * 2; // convert complex strides to Float64 strides
	const sz2 = strideZ2 * 2;
	const oz = offsetZ * 2;

	// Initialize IFAIL
	info = 0;
	for ( i = 0; i < M; i++ ) {
		IFAIL[ offsetIFAIL + i * strideIFAIL ] = -1; // -1 = none (reference: 0)
	}

	// The public entry points reject N < 0 and M < 0 || M > N (INFO = -1, -4)

	// Validate ordering
	for ( j = 1; j < M; j++ ) {
		if ( IBLOCK[ offsetIBLOCK + j * strideIBLOCK ] < IBLOCK[ offsetIBLOCK + ( j - 1 ) * strideIBLOCK ] ) {
			return -6;
		}
		if ( IBLOCK[ offsetIBLOCK + j * strideIBLOCK ] === IBLOCK[ offsetIBLOCK + ( j - 1 ) * strideIBLOCK ] && w[ offsetW + j * strideW ] < w[ offsetW + ( j - 1 ) * strideW ] ) {
			return -5;
		}
	}

	// Quick return
	if ( N === 0 || M === 0 ) {
		return 0;
	}
	if ( N === 1 ) {
		// Z(1,1) = CONE = (1.0, 0.0)
		zv[ oz ] = 1.0;
		zv[ oz + 1 ] = 0.0;
		return 0;
	}

	// Initialize seed
	const iseed = ISEED;
	iseed.fill( 1 );

	// Initialize pointers into WORK
	const indrv1 = offsetWork;
	const indrv2 = indrv1 + N * strideWork;
	const indrv3 = indrv2 + N * strideWork;
	const indrv4 = indrv3 + N * strideWork;
	const indrv5 = indrv4 + N * strideWork;

	j1 = 0;

	for ( nblk = 0; nblk <= IBLOCK[ offsetIBLOCK + ( M - 1 ) * strideIBLOCK ]; nblk++ ) {
		if ( nblk === 0 ) {
			b1 = 0;
		} else {
			b1 = ISPLIT[ offsetISPLIT + ( nblk - 1 ) * strideISPLIT ] + 1; // ISPLIT holds 0-based last rows
		}
		bn = ISPLIT[ offsetISPLIT + nblk * strideISPLIT ];
		blksiz = bn - b1 + 1;

		if ( blksiz !== 1 ) {
			gpind = j1;

			onenrm = Math.abs( d[ offsetD + b1 * strideD ] ) + Math.abs( e[ offsetE + b1 * strideE ] );
			onenrm = maxnum( onenrm, Math.abs( d[ offsetD + bn * strideD ] ) + Math.abs( e[ offsetE + ( bn - 1 ) * strideE ] ) );
			for ( i = b1 + 1; i <= bn - 1; i++ ) {
				onenrm = maxnum( onenrm, Math.abs( d[ offsetD + i * strideD ] ) + Math.abs( e[ offsetE + ( i - 1 ) * strideE ] ) + Math.abs( e[ offsetE + i * strideE ] ) );
			}
			ortol = ODM3 * onenrm;
			dtpcrt = Math.sqrt( ODM1 / blksiz );
		}

		jblk = 0;

		for ( j = j1; j < M; j++ ) {
			if ( IBLOCK[ offsetIBLOCK + j * strideIBLOCK ] !== nblk ) {
				j1 = j;
				break;
			}
			jblk++;
			xj = w[ offsetW + j * strideW ];

			if ( blksiz === 1 ) {
				WORK[ indrv1 ] = 1.0;
				_storeEigenvectorComplex( N, zv, sz1, sz2, oz, WORK, strideWork, indrv1, b1, blksiz, j );
				xjm = xj;
				if ( j === M - 1 ) {
					j1 = M;
				}
				continue;
			}

			if ( jblk > 1 ) {
				eps1 = Math.abs( EPS * xj );
				pertol = TEN * eps1;
				sep = xj - xjm;
				if ( sep < pertol ) {
					xj = xjm + pertol;
				}
			}

			its = 0;
			nrmchk = 0;

			dlarnv( 2, iseed, 1, 0, blksiz, WORK, strideWork, indrv1 );

			dcopy( blksiz, d, strideD, offsetD + b1 * strideD, WORK, strideWork, indrv4 );
			dcopy( blksiz - 1, e, strideE, offsetE + b1 * strideE, WORK, strideWork, indrv2 + strideWork );
			dcopy( blksiz - 1, e, strideE, offsetE + b1 * strideE, WORK, strideWork, indrv3 );

			tol = 0.0;
			dlagtf( blksiz, WORK, strideWork, indrv4, xj, WORK, strideWork, indrv2 + strideWork, WORK, strideWork, indrv3, tol, WORK, strideWork, indrv5, IWORK, strideIWork, offsetIWork );

			while ( true ) { // eslint-disable-line no-constant-condition
				its++;
				if ( its > MAXITS ) {
					info++;
					IFAIL[ offsetIFAIL + ( info - 1 ) * strideIFAIL ] = j; // 0-based (the reference's J is 1-based)
					break;
				}

				jmax = idamax( blksiz, WORK, strideWork, indrv1 );
				scl = blksiz * onenrm * maxnum( EPS, Math.abs( WORK[ indrv4 + ( blksiz - 1 ) * strideWork ] ) ) / Math.abs( WORK[ indrv1 + jmax * strideWork ] );
				dscal( blksiz, scl, WORK, strideWork, indrv1 );

				tolOut[ 0 ] = tol;
				dlagts( -1, blksiz, WORK, strideWork, indrv4, WORK, strideWork, indrv2 + strideWork, WORK, strideWork, indrv3, WORK, strideWork, indrv5, IWORK, strideIWork, offsetIWork, WORK, strideWork, indrv1, tolOut );
				tol = tolOut[ 0 ];

				// Reorthogonalize: use real parts of Z columns (since eigenvectors are real)
				if ( jblk !== 1 ) {
					if ( Math.abs( xj - xjm ) > ortol ) {
						gpind = j;
					}
					if ( gpind !== j ) {
						for ( i = gpind; i < j; i++ ) {
							// Dot product of WORK[indrv1..] with real parts of Z(b1:bn, i)
							ztr = 0.0;
							for ( jr = 0; jr < blksiz; jr++ ) {
								ztr += WORK[ indrv1 + jr * strideWork ] * zv[ oz + ( b1 + jr ) * sz1 + i * sz2 ]; // real part of Z(b1+jr, i)
							}
							// Subtract ztr * real(Z(:,i)) from WORK
							for ( jr = 0; jr < blksiz; jr++ ) {
								WORK[ indrv1 + jr * strideWork ] -= ztr * zv[ oz + ( b1 + jr ) * sz1 + i * sz2 ];
							}
						}
					}
				}

				jmax = idamax( blksiz, WORK, strideWork, indrv1 );
				nrm = Math.abs( WORK[ indrv1 + jmax * strideWork ] );

				if ( nrm < dtpcrt ) {
					continue;
				}
				nrmchk++;
				if ( nrmchk < EXTRA + 1 ) {
					continue;
				}
				break;
			}

			scl = 1.0 / dnrm2( blksiz, WORK, strideWork, indrv1 );
			jmax = idamax( blksiz, WORK, strideWork, indrv1 );
			if ( WORK[ indrv1 + jmax * strideWork ] < 0.0 ) {
				scl = -scl;
			}
			dscal( blksiz, scl, WORK, strideWork, indrv1 );

			_storeEigenvectorComplex( N, zv, sz1, sz2, oz, WORK, strideWork, indrv1, b1, blksiz, j );

			xjm = xj;

			if ( j === M - 1 ) {
				j1 = M;
			}
		}
	}

	return info;
}

/**
* Store eigenvector from WORK into column j of Z (complex, imaginary parts = 0).
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @param {Float64Array} zv - Float64 view of Z
* @param {integer} sz1 - Float64 row stride
* @param {integer} sz2 - Float64 column stride
* @param {NonNegativeInteger} oz - Float64 base offset
* @param {Float64Array} WORK - workspace
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} indrv1 - offset in WORK
* @param {NonNegativeInteger} b1 - 0-based start row
* @param {NonNegativeInteger} blksiz - block size
* @param {NonNegativeInteger} j - 0-based column index
*/
function _storeEigenvectorComplex( N, zv, sz1, sz2, oz, WORK, strideWork, indrv1, b1, blksiz, j ) {
	let idx, i;

	// Zero entire column
	for ( i = 0; i < N; i++ ) {
		idx = oz + i * sz1 + j * sz2;
		zv[ idx ] = 0.0;     // real part
		zv[ idx + 1 ] = 0.0; // imag part
	}
	// Store eigenvector (real values, imag = 0)
	for ( i = 0; i < blksiz; i++ ) {
		idx = oz + ( b1 + i ) * sz1 + j * sz2;
		zv[ idx ] = WORK[ indrv1 + i * strideWork ];
		zv[ idx + 1 ] = 0.0;
	}
}


// EXPORTS //

export default zstein;
