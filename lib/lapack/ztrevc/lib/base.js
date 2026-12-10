/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, no-mixed-operators, max-lines-per-function */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { maxnum, reinterpret } from '../../../util.js';
import dzasum from '../../../blas/dzasum/lib/base.js';
import izamax from '../../../blas/izamax/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zlatrs from '../../zlatrs/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const RSCALAR = { 're': 0.0, 'im': 0.0 }; // real scalar argument: only .re is set, .im stays 0

const ZERO = 0.0;
const ONE = 1.0;
const CMONE = new Complex128( 1.0, 0.0 );

const UNFL = dlamch( 'safe-minimum' );
const ULP = dlamch( 'precision' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SCALE = new Float64Array( 1 );


// FUNCTIONS //

/**
* Computes CABS1(z) = |Re(z)| + |Im(z)| from a Float64 view at index idx.
*
* @private
* @param {Float64Array} v - Float64 view of complex array
* @param {integer} idx - Float64 index (points to real part)
* @returns {number} CABS1 value
*/
function cabs1At( v, idx ) {
	return Math.abs( v[ idx ] ) + Math.abs( v[ idx + 1 ] );
}


// MAIN //

/**
* Computes some or all of the right and/or left eigenvectors of a complex upper triangular matrix T.
*
* The right eigenvector x and the left eigenvector y of T corresponding
* to an eigenvalue w are defined by: T\*x = w\*x, y^H\*T = w\*y^H
*
* @private
* @param {('left'|'right'|'both')} side - `'right'`, `'left'`, or `'both'`
* @param {('all'|'backtransform'|'selected')} howmny - `'all'`, `'backtransform'`, or `'selected'`
* @param {Uint8Array} SELECT - boolean selection array (used only if howmny=`'selected'`)
* @param {integer} strideSELECT - stride for SELECT
* @param {NonNegativeInteger} offsetSELECT - offset for SELECT
* @param {NonNegativeInteger} N - order of matrix T
* @param {Complex128Array} T - upper triangular Schur matrix (N x N)
* @param {integer} strideT1 - first dimension stride of T (complex elements)
* @param {integer} strideT2 - second dimension stride of T (complex elements)
* @param {NonNegativeInteger} offsetT - offset for T (complex elements)
* @param {Complex128Array} VL - left eigenvector matrix
* @param {integer} strideVL1 - first dimension stride of VL (complex elements)
* @param {integer} strideVL2 - second dimension stride of VL (complex elements)
* @param {NonNegativeInteger} offsetVL - offset for VL (complex elements)
* @param {Complex128Array} VR - right eigenvector matrix
* @param {integer} strideVR1 - first dimension stride of VR (complex elements)
* @param {integer} strideVR2 - second dimension stride of VR (complex elements)
* @param {NonNegativeInteger} offsetVR - offset for VR (complex elements)
* @param {NonNegativeInteger} mm - number of columns available in VL/VR
* @param {Int32Array} M - output (length-1 array): the number of columns in the arrays VL and/or VR actually used to store the eigenvectors
* @param {Complex128Array} WORK - complex workspace of length at least 2*N
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - offset for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace of length at least N
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - offset for RWORK
* @returns {integer} status code (0 = success)
*
* @example
* import Complex128Array from '@stdlib/array/complex128/lib/index.js';
* import ztrevc from '@rreusser/blahpack/lapack/ztrevc';
*
* var T = new Complex128Array( [ 2, 1, 0, 0, 0, 0, 1, 0.5, 3, -1, 0, 0, 0.5, -0.5, 1, 1, 4, 0.5 ] );
* var VR = new Complex128Array( 9 );
* var VL = new Complex128Array( 9 );
* var WORK = new Complex128Array( 6 );
* var RWORK = new Float64Array( 3 );
*
* var info = ztrevc.strided( 'both', 'all', new Uint8Array( 3 ), 1, 0, 3, T, 1, 3, 0, VL, 1, 3, 0, VR, 1, 3, 0, 3, 0, WORK, 1, 0, RWORK, 1, 0 );
* // info => 0
*/
function ztrevc( side, howmny, SELECT, strideSELECT, offsetSELECT, N, T, strideT1, strideT2, offsetT, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, mm, M, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) { // eslint-disable-line max-len, max-params
	let remax, smin, is, ki, ii, re, im, j, k, m;

	// Decode side
	const bothv = ( side === 'both' );
	const rightv = ( side === 'right' ) || bothv;
	const leftv = ( side === 'left' ) || bothv;

	// Decode howmny
	const over = ( howmny === 'backtransform' );
	const somev = ( howmny === 'selected' );

	// Count selected eigenvectors
	if ( somev ) {
		m = 0;
		for ( j = 0; j < N; j++ ) {
			if ( SELECT[ offsetSELECT + j * strideSELECT ] ) {
				m += 1;
			}
		}
	} else {
		m = N;
	}
	M[ 0 ] = m;

	// Quick return
	if ( N === 0 ) {
		return 0;
	}

	// Machine constants
	const smlnum = UNFL * ( N / ULP );

	// Float64 views for element access
	const tv = reinterpret( T, 0 );
	const wv = reinterpret( WORK, 0 );
	const vlv = reinterpret( VL, 0 );
	const vrv = reinterpret( VR, 0 );

	// Float64 strides (complex stride * 2)
	const sT1 = strideT1 * 2;
	const sT2 = strideT2 * 2;
	const sVL1 = strideVL1 * 2;
	const sVL2 = strideVL2 * 2;
	const sVR1 = strideVR1 * 2;
	const sVR2 = strideVR2 * 2;
	const sW = strideWork * 2;
	const oT = offsetT * 2;
	const oVL = offsetVL * 2;
	const oVR = offsetVR * 2;
	const oW = offsetWork * 2;

	// scale is passed to zlatrs as Float64Array
	const scale = SCALE;
	scale[ 0 ] = 0.0;

	// Store the diagonal of T in WORK(N..2N-1) (complex elements N through 2N-1)
	for ( j = 0; j < N; j++ ) {
		// WORK(j+N) = T(j,j) -- copy diagonal
		wv[ oW + ( j + N ) * sW ] = tv[ oT + j * sT1 + j * sT2 ];
		wv[ oW + ( j + N ) * sW + 1 ] = tv[ oT + j * sT1 + j * sT2 + 1 ];
	}

	// Compute column norms of strictly upper triangular part into RWORK
	RWORK[ offsetRWork ] = ZERO;
	for ( j = 1; j < N; j++ ) {
		// Dzasum expects Complex128Array, stride in complex elements, offset in complex elements
		RWORK[ offsetRWork + j * strideRWork ] = dzasum( j, T, strideT1, offsetT + j * strideT2 );
	}

	// ---- Right eigenvectors ----
	if ( rightv ) {
		is = m - 1; // 0-based column index in VR (counts down)
		for ( ki = N - 1; ki >= 0; ki-- ) {
			if ( somev ) {
				if ( !SELECT[ offsetSELECT + ki * strideSELECT ] ) {
					continue;
				}
			}
			smin = maxnum( ULP * cabs1At( tv, oT + ki * sT1 + ki * sT2 ), smlnum );

			// WORK(0) = CMONE (1,0)
			wv[ oW ] = ONE;
			wv[ oW + 1 ] = ZERO;

			// Form right-hand side: WORK(k) = -T(k,ki) for k=0..ki-1
			for ( k = 0; k < ki; k++ ) {
				// WORK(k) = -T(k, ki)
				wv[ oW + k * sW ] = -tv[ oT + k * sT1 + ki * sT2 ];
				wv[ oW + k * sW + 1 ] = -tv[ oT + k * sT1 + ki * sT2 + 1 ];
			}

			// Modify diagonal of T: T(k,k) = T(k,k) - T(ki,ki), clamped by smin
			for ( k = 0; k < ki; k++ ) {
				// T(k,k) -= T(ki,ki)
				tv[ oT + k * sT1 + k * sT2 ] -= tv[ oT + ki * sT1 + ki * sT2 ];
				tv[ oT + k * sT1 + k * sT2 + 1 ] -= tv[ oT + ki * sT1 + ki * sT2 + 1 ];
				if ( cabs1At( tv, oT + k * sT1 + k * sT2 ) < smin ) {
					tv[ oT + k * sT1 + k * sT2 ] = smin;
					tv[ oT + k * sT1 + k * sT2 + 1 ] = ZERO;
				}
			}

			if ( ki > 0 ) {
				// Solve upper triangular system using zlatrs
				// zlatrs( uplo, trans, diag, normin, N, A, strideA1, strideA2, offsetA, x, strideX, offsetX, scale, CNORM, strideCNORM, offsetCNORM )
				zlatrs( 'upper', 'no-transpose', 'non-unit', 'yes', ki, T, strideT1, strideT2, offsetT, WORK, strideWork, offsetWork, scale, RWORK, strideRWork, offsetRWork );

				// WORK(ki) = scale
				wv[ oW + ki * sW ] = scale[ 0 ];
				wv[ oW + ki * sW + 1 ] = ZERO;
			}

			if ( over ) {
				// Back-transform: VR(:,ki) = VR(:,0:ki-1) * WORK(0:ki-1) + scale * VR(:,ki)
				if ( ki > 0 ) {
					RSCALAR.re = scale[ 0 ];
					zgemv( 'no-transpose', N, ki, CMONE, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, offsetWork, RSCALAR, VR, strideVR1, offsetVR + ki * strideVR2 );
				}

				ii = izamax( N, VR, strideVR1, offsetVR + ki * strideVR2 );
				remax = ONE / cabs1At( vrv, oVR + ii * sVR1 + ki * sVR2 );
				zdscal( N, remax, VR, strideVR1, offsetVR + ki * strideVR2 );
			} else {
				// Copy WORK(0..ki) to VR(0..ki, is)
				zcopy( ki + 1, WORK, strideWork, offsetWork, VR, strideVR1, offsetVR + is * strideVR2 );

				// Find element with largest CABS1 for normalization
				ii = izamax( ki + 1, VR, strideVR1, offsetVR + is * strideVR2 );
				remax = ONE / cabs1At( vrv, oVR + ii * sVR1 + is * sVR2 );
				zdscal( ki + 1, remax, VR, strideVR1, offsetVR + is * strideVR2 );

				// Zero out elements ki+1..N-1
				for ( k = ki + 1; k < N; k++ ) {
					vrv[ oVR + k * sVR1 + is * sVR2 ] = ZERO;
					vrv[ oVR + k * sVR1 + is * sVR2 + 1 ] = ZERO;
				}
			}

			// Restore diagonal of T from WORK(k+N)
			for ( k = 0; k < ki; k++ ) {
				tv[ oT + k * sT1 + k * sT2 ] = wv[ oW + ( k + N ) * sW ];
				tv[ oT + k * sT1 + k * sT2 + 1 ] = wv[ oW + ( k + N ) * sW + 1 ];
			}

			is -= 1;
		}
	}

	// ---- Left eigenvectors ----
	if ( leftv ) {
		is = 0; // 0-based column index in VL (counts up)
		for ( ki = 0; ki < N; ki++ ) {
			if ( somev ) {
				if ( !SELECT[ offsetSELECT + ki * strideSELECT ] ) {
					continue;
				}
			}
			smin = maxnum( ULP * cabs1At( tv, oT + ki * sT1 + ki * sT2 ), smlnum );

			// WORK(N-1) = CMONE (use index N-1 as the ki-th slot marker, but Fortran uses WORK(N)=CMONE)

			// In Fortran: WORK(N) = CMONE; here we use 0-based: WORK(N-1) would be wrong.

			// Actually re-reading: Fortran WORK(N) = CMONE, and WORK(K) for K=KI+1..N.

			// In 0-based: WORK(N-1) = CMONE
			wv[ oW + ( N - 1 ) * sW ] = ONE;
			wv[ oW + ( N - 1 ) * sW + 1 ] = ZERO;

			// Form right-hand side: WORK(k) = -conj(T(ki,k)) for k=ki+1..N-1
			for ( k = ki + 1; k < N; k++ ) {
				// WORK(k) = -conj(T(ki,k))
				re = tv[ oT + ki * sT1 + k * sT2 ];
				im = tv[ oT + ki * sT1 + k * sT2 + 1 ];
				wv[ oW + k * sW ] = -re;
				wv[ oW + k * sW + 1 ] = im; // conjugate: negate imag, then negate both = negate real, keep imag
			}

			// Modify diagonal: T(k,k) -= T(ki,ki), clamped by smin
			for ( k = ki + 1; k < N; k++ ) {
				tv[ oT + k * sT1 + k * sT2 ] -= tv[ oT + ki * sT1 + ki * sT2 ];
				tv[ oT + k * sT1 + k * sT2 + 1 ] -= tv[ oT + ki * sT1 + ki * sT2 + 1 ];
				if ( cabs1At( tv, oT + k * sT1 + k * sT2 ) < smin ) {
					tv[ oT + k * sT1 + k * sT2 ] = smin;
					tv[ oT + k * sT1 + k * sT2 + 1 ] = ZERO;
				}
			}

			if ( ki < N - 1 ) {
				// Solve using conjugate transpose of upper triangular part
				// Zlatrs on T(ki+1:N-1, ki+1:N-1)
				zlatrs( 'upper', 'conjugate-transpose', 'non-unit', 'yes', N - ki - 1, T, strideT1, strideT2, offsetT + ( ki + 1 ) * strideT1 + ( ki + 1 ) * strideT2, WORK, strideWork, offsetWork + ( ki + 1 ) * strideWork, scale, RWORK, strideRWork, offsetRWork );

				// WORK(ki) = scale
				wv[ oW + ki * sW ] = scale[ 0 ];
				wv[ oW + ki * sW + 1 ] = ZERO;
			}

			if ( over ) {
				// Back-transform
				if ( ki < N - 1 ) {
					RSCALAR.re = scale[ 0 ];
					zgemv( 'no-transpose', N, N - ki - 1, CMONE, VL, strideVL1, strideVL2, offsetVL + ( ki + 1 ) * strideVL2, WORK, strideWork, offsetWork + ( ki + 1 ) * strideWork, RSCALAR, VL, strideVL1, offsetVL + ki * strideVL2 );
				}

				ii = izamax( N, VL, strideVL1, offsetVL + ki * strideVL2 );
				remax = ONE / cabs1At( vlv, oVL + ii * sVL1 + ki * sVL2 );
				zdscal( N, remax, VL, strideVL1, offsetVL + ki * strideVL2 );
			} else {
				// Copy WORK(ki..N-1) to VL(ki..N-1, is)
				zcopy( N - ki, WORK, strideWork, offsetWork + ki * strideWork, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 );

				// Find element with largest CABS1 for normalization
				ii = izamax( N - ki, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 ) + ki;
				remax = ONE / cabs1At( vlv, oVL + ii * sVL1 + is * sVL2 );
				zdscal( N - ki, remax, VL, strideVL1, offsetVL + ki * strideVL1 + is * strideVL2 );

				// Zero out elements 0..ki-1
				for ( k = 0; k < ki; k++ ) {
					vlv[ oVL + k * sVL1 + is * sVL2 ] = ZERO;
					vlv[ oVL + k * sVL1 + is * sVL2 + 1 ] = ZERO;
				}
			}

			// Restore diagonal of T from WORK(k+N)
			for ( k = ki + 1; k < N; k++ ) {
				tv[ oT + k * sT1 + k * sT2 ] = wv[ oW + ( k + N ) * sW ];
				tv[ oT + k * sT1 + k * sT2 + 1 ] = wv[ oW + ( k + N ) * sW + 1 ];
			}

			is += 1;
		}
	}

	return 0;
}


// EXPORTS //

export default ztrevc;
