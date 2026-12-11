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

import dtrexc from '../../dtrexc/lib/base.js';
import dtrsyl from '../../dtrsyl/lib/base.js';
import dlacn2 from '../../dlacn2/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlange from '../../dlange/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const IFST = new Int32Array( 1 );
const ILST = new Int32Array( 1 );
const SCAL_ARR = new Float64Array( 1 );
const EST = new Float64Array( 1 );
const KASE = new Int32Array( 1 );
const ISAVE = new Int32Array( 3 );


// MAIN //

/**
* Reorders the real Schur factorization of a real matrix A = Q·T·Qᵀ
* so that a selected cluster of eigenvalues appears in the leading diagonal
* blocks of the upper quasi-triangular matrix T, and the leading columns
* of Q form an orthonormal basis of the corresponding right invariant subspace.
*
* Optionally computes the reciprocal condition numbers of the cluster (S)
* and of the invariant subspace (SEP).
*
* @private
* @param {('none'|'eigenvalues'|'subspace'|'both')} job - `'none'`, `'eigenvalues'`, `'subspace'`, or `'both'`
* @param {('none'|'update')} compq - `'update'` or `'none'`
* @param {Uint8Array} SELECT - boolean array of length N indicating selected eigenvalues
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - starting index for SELECT
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} T - N-by-N upper quasi-triangular matrix (Schur form)
* @param {integer} strideT1 - stride of the first dimension of T
* @param {integer} strideT2 - stride of the second dimension of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {Float64Array} Q - N-by-N orthogonal matrix of Schur vectors
* @param {integer} strideQ1 - stride of the first dimension of Q
* @param {integer} strideQ2 - stride of the second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Float64Array} WR - output: real parts of eigenvalues
* @param {integer} strideWR - stride for WR
* @param {NonNegativeInteger} offsetWR - starting index for WR
* @param {Float64Array} WI - output: imaginary parts of eigenvalues
* @param {integer} strideWI - stride for WI
* @param {NonNegativeInteger} offsetWI - starting index for WI
* @param {Int32Array} M - output: M[0] = dimension of selected subspace
* @param {Float64Array} s - output: s[0] = reciprocal condition number of selected cluster
* @param {Float64Array} sep - output: sep[0] = reciprocal condition number of subspace
* @param {Float64Array} WORK - workspace (length `>= max(1, N)` for `job='none'`, `>= max(1, M*(N-M))` for `job='eigenvalues'`, `>= max(1, 2*M*(N-M))` for `job='subspace'` or `job='both'`)
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer workspace (length `>= 1` for `job='none'` or `job='eigenvalues'`, `>= max(1, M*(N-M))` for `job='subspace'` or `job='both'`)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info (0 = success, 1 = reordering failed)
*/
function dtrsen( job, compq, SELECT, strideSELECT, offsetSELECT, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, WR, strideWR, offsetWR, WI, strideWI, offsetWI, M, s, sep, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	const ifst = IFST;
	const ilst = ILST;
	let scalArr, liwmin, lwmin, rnorm, scale, isave, ierr, pair, swap, info;
	let kase, est, ks, kk, k;

	const wantbh = ( job === 'both' );
	const wants = ( job === 'eigenvalues' ) || wantbh;
	const wantsp = ( job === 'subspace' ) || wantbh;

	info = 0;

	// Caller owns the workspace; derive the available length so the retained
	// (never-taken) workspace-query path stays consistent.
	const lwork = Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) );
	const lquery = ( lwork === -1 );

	// Count the selected eigenvalues
	M[ 0 ] = 0;
	pair = false;
	for ( k = 0; k < N; k++ ) {
		if ( pair ) {
			pair = false;
		} else if ( k < N - 1 ) {
			if ( T[ offsetT + (k + 1) * strideT1 + k * strideT2 ] === ZERO ) {
				if ( SELECT[ offsetSELECT + k * strideSELECT ] ) {
					M[ 0 ] += 1;
				}
			} else {
				pair = true;
				if ( SELECT[ offsetSELECT + k * strideSELECT ] || SELECT[ offsetSELECT + (k + 1) * strideSELECT ] ) {
					M[ 0 ] += 2;
				}
			}
		} else if ( SELECT[ offsetSELECT + (N - 1) * strideSELECT ] ) {
			M[ 0 ] += 1;
		}
	}

	const n1 = M[ 0 ];
	const n2 = N - M[ 0 ];
	const nn = n1 * n2;

	if ( wantsp ) {
		lwmin = Math.max( 1, 2 * nn );
		liwmin = Math.max( 1, nn );
	} else if ( job === 'none' ) {
		lwmin = Math.max( 1, N );
		liwmin = 1;
	} else { // job === 'E'
		lwmin = Math.max( 1, nn );
		liwmin = 1;
	}

	if ( info === 0 ) {
		WORK[ offsetWork ] = lwmin;
		IWORK[ offsetIWork ] = liwmin;
	}

	if ( lquery ) {
		return info;
	}

	// Quick return if possible
	if ( M[ 0 ] === N || M[ 0 ] === 0 ) {
		if ( wants ) {
			s[ 0 ] = ONE;
		}
		if ( wantsp ) {
			sep[ 0 ] = dlange( 'one-norm', N, N, T, strideT1, strideT2, offsetT, WORK, strideWork, offsetWork );
		}
		// Extract eigenvalues and return
		extractEigenvalues( N, T, strideT1, strideT2, offsetT, WR, strideWR, offsetWR, WI, strideWI, offsetWI );
		WORK[ offsetWork ] = lwmin;
		IWORK[ offsetIWork ] = liwmin;
		return info;
	}

	// Reorder eigenvalues using dtrexc
	ks = 0;
	pair = false;
	for ( k = 0; k < N; k++ ) {
		if ( pair ) {
			pair = false;
		} else {
			swap = !!SELECT[ offsetSELECT + k * strideSELECT ];
			if ( k < N - 1 ) {
				if ( T[ offsetT + (k + 1) * strideT1 + k * strideT2 ] !== ZERO ) {
					pair = true;
					swap = swap || !!SELECT[ offsetSELECT + (k + 1) * strideSELECT ];
				}
			}
			if ( swap ) {
				ks += 1;

				// dtrexc takes IFST and ILST 0-based
				ierr = 0;
				kk = k + 1; // Convert 0-based k to 1-based
				if ( kk !== ks ) {
					ifst[ 0 ] = kk - 1;
					ilst[ 0 ] = ks - 1;
					const res = dtrexc( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst, WORK, strideWork, offsetWork );
					ierr = res;
				}
				if ( ierr === 1 || ierr === 2 ) {
					// Reordering failed
					info = 1;
					if ( wants ) {
						s[ 0 ] = ZERO;
					}
					if ( wantsp ) {
						sep[ 0 ] = ZERO;
					}
					// Still extract eigenvalues from partially reordered T
					extractEigenvalues( N, T, strideT1, strideT2, offsetT, WR, strideWR, offsetWR, WI, strideWI, offsetWI );
					WORK[ offsetWork ] = lwmin;
					IWORK[ offsetIWork ] = liwmin;
					return info;
				}
				if ( pair ) {
					ks += 1;
				}
			}
		}
	}

	if ( wants ) {
		// Solve Sylvester equation: T11*X - X*T22 = scale*T12
		// Copy T12 into WORK
		dlacpy( 'all', n1, n2, T, strideT1, strideT2, offsetT + n1 * strideT2, WORK, 1, n1, offsetWork );

		scalArr = SCAL_ARR;
		ierr = dtrsyl( 'no-transpose', 'no-transpose', -1, n1, n2, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + n1 * strideT1 + n1 * strideT2, WORK, 1, n1, offsetWork, scalArr );
		scale = scalArr[ 0 ];

		// Compute S = scale / (sqrt(scale^2 / rnorm + rnorm) * sqrt(rnorm))
		rnorm = dlange( 'frobenius', n1, n2, WORK, 1, n1, offsetWork, WORK, 1, offsetWork );
		if ( rnorm === ZERO ) {
			s[ 0 ] = ONE;
		} else {
			s[ 0 ] = scale / ( Math.sqrt( scale * scale / rnorm + rnorm ) * Math.sqrt( rnorm ) );
		}
	}

	if ( wantsp ) {
		// Estimate the reciprocal condition number of the invariant subspace
		est = EST;
		est[ 0 ] = ZERO;
		kase = KASE;
		kase[ 0 ] = 0;
		isave = ISAVE;
		isave.fill( 0 );

		scalArr = SCAL_ARR;
		scalArr[ 0 ] = 0.0;

		while ( true ) { // eslint-disable-line no-constant-condition
			dlacn2( nn, WORK, 1, offsetWork + nn, WORK, 1, offsetWork, IWORK, strideIWork, offsetIWork, est, kase, isave, 1, 0 );
			if ( kase[ 0 ] === 0 ) {
				break;
			}
			if ( kase[ 0 ] === 1 ) {
				// Solve T11*X - X*T22 = scale*WORK
				dtrsyl( 'no-transpose', 'no-transpose', -1, n1, n2, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + n1 * strideT1 + n1 * strideT2, WORK, 1, n1, offsetWork, scalArr );
			} else {
				// Solve T11^T*X - X*T22^T = scale*WORK
				dtrsyl( 'transpose', 'transpose', -1, n1, n2, T, strideT1, strideT2, offsetT, T, strideT1, strideT2, offsetT + n1 * strideT1 + n1 * strideT2, WORK, 1, n1, offsetWork, scalArr );
			}
		}

		sep[ 0 ] = scalArr[ 0 ] / est[ 0 ];
	}

	// Extract eigenvalues from the reordered Schur form
	extractEigenvalues( N, T, strideT1, strideT2, offsetT, WR, strideWR, offsetWR, WI, strideWI, offsetWI );

	WORK[ offsetWork ] = lwmin;
	IWORK[ offsetIWork ] = liwmin;

	return info;
}

/**
* Extracts eigenvalues from a quasi-triangular matrix.
*
* @private
* @param {number} N - order of the matrix T
* @param {Float64Array} T - N-by-N upper quasi-triangular matrix (Schur form)
* @param {number} strideT1 - stride of the first dimension of T
* @param {number} strideT2 - stride of the second dimension of T
* @param {number} offsetT - starting index for T
* @param {Float64Array} WR - output: real parts of eigenvalues
* @param {number} strideWR - stride for WR
* @param {number} offsetWR - starting index for WR
* @param {Float64Array} WI - output: imaginary parts of eigenvalues
* @param {number} strideWI - stride for WI
* @param {number} offsetWI - starting index for WI
*/
function extractEigenvalues( N, T, strideT1, strideT2, offsetT, WR, strideWR, offsetWR, WI, strideWI, offsetWI ) {
	let k;
	for ( k = 0; k < N; k++ ) {
		WR[ offsetWR + k * strideWR ] = T[ offsetT + k * strideT1 + k * strideT2 ];
		WI[ offsetWI + k * strideWI ] = ZERO;
	}
	for ( k = 0; k < N - 1; k++ ) {
		if ( T[ offsetT + (k + 1) * strideT1 + k * strideT2 ] !== ZERO ) {
			WI[ offsetWI + k * strideWI ] = Math.sqrt( Math.abs( T[ offsetT + k * strideT1 + (k + 1) * strideT2 ] ) ) * Math.sqrt( Math.abs( T[ offsetT + (k + 1) * strideT1 + k * strideT2 ] ) );
			WI[ offsetWI + (k + 1) * strideWI ] = -WI[ offsetWI + k * strideWI ];
		}
	}
}


// EXPORTS //

export default dtrsen;
