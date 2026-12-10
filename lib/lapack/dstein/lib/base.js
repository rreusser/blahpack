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

import { maxnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlarnv from '../../dlarnv/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';
import ddot from '../../../blas/ddot/lib/base.js';
import dnrm2 from '../../../blas/dnrm2/lib/base.js';
import daxpy from '../../../blas/daxpy/lib/base.js';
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
* @param {Float64Array} Z - output eigenvectors (N x M column-major)
* @param {integer} strideZ1 - first dimension stride for Z
* @param {integer} strideZ2 - second dimension stride for Z
* @param {NonNegativeInteger} offsetZ - offset for Z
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
function dstein( N, d, strideD, offsetD, e, strideE, offsetE, M, w, strideW, offsetW, IBLOCK, strideIBLOCK, offsetIBLOCK, ISPLIT, strideISPLIT, offsetISPLIT, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork, IFAIL, strideIFAIL, offsetIFAIL ) { // eslint-disable-line max-len, max-params
	const tolOut = TOL_OUT;
	let nrmchk, dtpcrt = NaN, onenrm = NaN, blksiz = NaN, pertol, gpind = NaN, ortol = NaN, jblk, jmax, info;
	let nblk, eps1, its, scl, sep, tol, nrm, xjm, ztr = NaN, xj, b1 = NaN, bn, j1, j = NaN, i = NaN;
	xjm = 0.0; // Assigned before every read (jblk > 1); initialized so the type checker can see it

	// Initialize IFAIL
	info = 0;
	for ( i = 0; i < M; i++ ) {
		IFAIL[ offsetIFAIL + i * strideIFAIL ] = -1; // -1 = none (reference: 0)
	}

	// The public entry points reject N < 0 and M < 0 || M > N (INFO = -1, -4)

	// Validate ordering of eigenvalues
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
		Z[ offsetZ ] = 1.0;
		return 0;
	}

	// Initialize seed for random number generator
	const iseed = ISEED;
	iseed.fill( 1 );

	// Initialize pointers into WORK (these are 0-based offsets in terms of strideWork)
	const indrv1 = offsetWork;
	const indrv2 = indrv1 + N * strideWork;
	const indrv3 = indrv2 + N * strideWork;
	const indrv4 = indrv3 + N * strideWork;
	const indrv5 = indrv4 + N * strideWork;

	// Compute eigenvectors of matrix blocks
	j1 = 0; // 0-based index into eigenvalue list

	for ( nblk = 0; nblk <= IBLOCK[ offsetIBLOCK + ( M - 1 ) * strideIBLOCK ]; nblk++ ) {
		// Find starting and ending indices of block nblk (0-based)
		if ( nblk === 0 ) {
			b1 = 0;
		} else {
			b1 = ISPLIT[ offsetISPLIT + ( nblk - 1 ) * strideISPLIT ] + 1; // ISPLIT holds 0-based last rows
		}
		bn = ISPLIT[ offsetISPLIT + nblk * strideISPLIT ];
		blksiz = bn - b1 + 1;

		if ( blksiz !== 1 ) {
			gpind = j1;

			// Compute reorthogonalization criterion and stopping criterion
			onenrm = Math.abs( d[ offsetD + b1 * strideD ] ) + Math.abs( e[ offsetE + b1 * strideE ] );
			onenrm = maxnum( onenrm, Math.abs( d[ offsetD + bn * strideD ] ) + Math.abs( e[ offsetE + ( bn - 1 ) * strideE ] ) );
			for ( i = b1 + 1; i <= bn - 1; i++ ) {
				onenrm = maxnum( onenrm, Math.abs( d[ offsetD + i * strideD ] ) + Math.abs( e[ offsetE + ( i - 1 ) * strideE ] ) + Math.abs( e[ offsetE + i * strideE ] ) );
			}
			ortol = ODM3 * onenrm;
			dtpcrt = Math.sqrt( ODM1 / blksiz );
		}

		// Loop through eigenvalues of block nblk
		jblk = 0;

		for ( j = j1; j < M; j++ ) {
			if ( IBLOCK[ offsetIBLOCK + j * strideIBLOCK ] !== nblk ) {
				j1 = j;
				break;
			}
			jblk++;
			xj = w[ offsetW + j * strideW ];

			// Skip all the work if the block size is one
			if ( blksiz === 1 ) {
				WORK[ indrv1 ] = 1.0;

				// Jump to store eigenvector
				_storeEigenvector( N, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indrv1, b1, blksiz, j );
				xjm = xj;
				if ( j === M - 1 ) {
					j1 = M;
				}
				continue;
			}

			// If eigenvalues j and j-1 are too close, add perturbation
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

			// Get random starting vector
			dlarnv( 2, iseed, 1, 0, blksiz, WORK, strideWork, indrv1 );

			// Copy the matrix T so it won't be destroyed in factorization
			dcopy( blksiz, d, strideD, offsetD + b1 * strideD, WORK, strideWork, indrv4 );
			dcopy( blksiz - 1, e, strideE, offsetE + b1 * strideE, WORK, strideWork, indrv2 + strideWork );
			dcopy( blksiz - 1, e, strideE, offsetE + b1 * strideE, WORK, strideWork, indrv3 );

			// Compute LU factors with partial pivoting (PT = LU)
			tol = 0.0;
			dlagtf( blksiz, WORK, strideWork, indrv4, xj, WORK, strideWork, indrv2 + strideWork, WORK, strideWork, indrv3, tol, WORK, strideWork, indrv5, IWORK, strideIWork, offsetIWork );

			// Inverse iteration loop
			while ( true ) { // eslint-disable-line no-constant-condition
				its++;
				if ( its > MAXITS ) {
					// Did not converge
					info++;
					IFAIL[ offsetIFAIL + ( info - 1 ) * strideIFAIL ] = j; // 0-based (the reference's J is 1-based)
					break;
				}

				// Normalize and scale the righthand side vector
				jmax = idamax( blksiz, WORK, strideWork, indrv1 );

				// jmax is 0-based
				scl = blksiz * onenrm * maxnum( EPS, Math.abs( WORK[ indrv4 + ( blksiz - 1 ) * strideWork ] ) ) / Math.abs( WORK[ indrv1 + jmax * strideWork ] );
				dscal( blksiz, scl, WORK, strideWork, indrv1 );

				// Solve the system LU = Pb
				tolOut[ 0 ] = tol;
				dlagts( -1, blksiz, WORK, strideWork, indrv4, WORK, strideWork, indrv2 + strideWork, WORK, strideWork, indrv3, WORK, strideWork, indrv5, IWORK, strideIWork, offsetIWork, WORK, strideWork, indrv1, tolOut );
				tol = tolOut[ 0 ];

				// Reorthogonalize by modified Gram-Schmidt
				if ( jblk !== 1 ) {
					if ( Math.abs( xj - xjm ) > ortol ) {
						gpind = j;
					}
					if ( gpind !== j ) {
						for ( i = gpind; i < j; i++ ) {
							ztr = -ddot( blksiz, WORK, strideWork, indrv1, Z, strideZ1, offsetZ + b1 * strideZ1 + i * strideZ2 );
							daxpy( blksiz, ztr, Z, strideZ1, offsetZ + b1 * strideZ1 + i * strideZ2, WORK, strideWork, indrv1 );
						}
					}
				}

				// Check the infinity norm of the iterate
				jmax = idamax( blksiz, WORK, strideWork, indrv1 );
				nrm = Math.abs( WORK[ indrv1 + jmax * strideWork ] );

				// Continue for additional iterations after norm reaches stopping criterion
				if ( nrm < dtpcrt ) {
					continue;
				}
				nrmchk++;
				if ( nrmchk < EXTRA + 1 ) {
					continue;
				}

				// Converged
				break;
			}

			// Accept iterate as jth eigenvector: normalize, fix sign, store
			scl = 1.0 / dnrm2( blksiz, WORK, strideWork, indrv1 );
			jmax = idamax( blksiz, WORK, strideWork, indrv1 );
			if ( WORK[ indrv1 + jmax * strideWork ] < 0.0 ) {
				scl = -scl;
			}
			dscal( blksiz, scl, WORK, strideWork, indrv1 );

			_storeEigenvector( N, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indrv1, b1, blksiz, j );

			// Save the shift to check eigenvalue spacing at next iteration
			xjm = xj;

			if ( j === M - 1 ) {
				j1 = M;
			}
		}
	}

	return info;
}

/**
* Store eigenvector from WORK into column j of Z. Zero out entire column first.
*
* @private
* @param {NonNegativeInteger} N - matrix order
* @param {Float64Array} Z - eigenvector matrix
* @param {integer} strideZ1 - row stride for Z
* @param {integer} strideZ2 - column stride for Z
* @param {NonNegativeInteger} offsetZ - base offset for Z
* @param {Float64Array} WORK - workspace containing eigenvector
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} indrv1 - offset in WORK for eigenvector data
* @param {NonNegativeInteger} b1 - 0-based start row of block
* @param {NonNegativeInteger} blksiz - block size
* @param {NonNegativeInteger} j - 0-based column index
*/
function _storeEigenvector( N, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, indrv1, b1, blksiz, j ) {
	let i;
	for ( i = 0; i < N; i++ ) {
		Z[ offsetZ + i * strideZ1 + j * strideZ2 ] = 0.0;
	}
	for ( i = 0; i < blksiz; i++ ) {
		Z[ offsetZ + ( b1 + i ) * strideZ1 + j * strideZ2 ] = WORK[ indrv1 + i * strideWork ];
	}
}


// EXPORTS //

export default dstein;
