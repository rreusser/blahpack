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

import { reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';
import ilaenv from '../../ilaenv/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dznrm2 from '../../../blas/dznrm2/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';
import zscal from '../../../blas/zscal/lib/base.js';
import zlange from '../../zlange/lib/base.js';
import zlascl from '../../zlascl/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zgebal from '../../zgebal/lib/base.js';
import zgebak from '../../zgebak/lib/base.js';
import zgehrd from '../../zgehrd/lib/base.js';
import zunghr from '../../zunghr/lib/base.js';
import zhseqr from '../../zhseqr/lib/base.js';
import { computeOptimalWorkSize as zlaqr0WorkOpt } from '../../zlaqr0/lib/base.js';
import ztrevc3, { computeOptimalWorkSize as ztrevc3WorkOpt } from '../../ztrevc3/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const SCALAR = { 're': 0.0, 'im': 0.0 };

const ZERO = 0.0;
const ONE = 1.0;

// Machine constants (hoisted to module scope)
const EPS = dlamch( 'precision' );
const SMLNUM_BASE = dlamch( 'safe-minimum' );
const SMLNUM = Math.sqrt( SMLNUM_BASE ) / EPS;
const BIGNUM = ONE / SMLNUM;

// Size of zgehrd's T block, `LDT*NBMAX` (65*64): the part of zgehrd's optimum (`N*NB + TSIZE`) beyond its `N*NB` panel, which the reference driver's MAXWRK omits; the `null` allocation includes it so that zgehrd runs blocked at its full block size
const TSIZE = 4160;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const M_ZGEEV = new Int32Array( 1 );
const ILO_OUT = new Int32Array( 1 );
const IHI_OUT = new Int32Array( 1 );
const DUM_ZGEEV = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length for ZGEEV (MAXWRK, its workspace query), with the reference's ILAENV block sizes for ZGEHRD and ZUNGHR, zgehrd's `TSIZE` added, ztrevc3's optimum and zhseqr's LWKOPT.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - whether left eigenvectors are computed
* @param {('no-vectors'|'compute-vectors')} jobvr - whether right eigenvectors are computed
* @param {NonNegativeInteger} N - order of the matrix
* @returns {PositiveInteger} optimal workspace length (complex elements)
*/
function computeOptimalWorkSize( jobvl, jobvr, N ) {
	let maxwrk;
	if ( N === 0 ) {
		return 1;
	}
	maxwrk = N + ( N * ilaenv( 1, 'ZGEHRD', ' ', N, 1, N, 0 ) ) + TSIZE;
	if ( jobvl === 'compute-vectors' || jobvr === 'compute-vectors' ) {
		maxwrk = Math.max( maxwrk, N + ( ( N - 1 ) * ilaenv( 1, 'ZUNGHR', ' ', N, 1, N, -1 ) ) );
		maxwrk = Math.max( maxwrk, N + ztrevc3WorkOpt( ( jobvl === 'compute-vectors' ) ? 'left' : 'right', 'backtransform', N ) );
	}
	// HSWORK, zhseqr's LWKOPT `max( max(1,N), LWKOPT of ZLAQR0 )` (from zlaqr0, so a test can stand in for zhseqr):
	return Math.max( maxwrk, N, zlaqr0WorkOpt( N, 1, N ), 2 * N );
}


// MAIN //

/**
* Computes the eigenvalues and, optionally, the left and/or right eigenvectors
* of a complex N-by-N nonsymmetric matrix A.
*
* The right eigenvector v(j) of A satisfies A · v(j) = λ(j) · v(j).
* The left eigenvector u(j) of A satisfies u(j)ᴴ · A = λ(j) · u(j)ᴴ.
*
* The computed eigenvectors are normalized to have Euclidean norm equal to 1
* and largest component real.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` or `'no-vectors'`
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` or `'no-vectors'`
* @param {NonNegativeInteger} N - order of matrix A
* @param {Complex128Array} A - input matrix (N x N), overwritten on exit
* @param {integer} strideA1 - first dimension stride of A (complex elements)
* @param {integer} strideA2 - second dimension stride of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} w - output: eigenvalues (length N)
* @param {integer} strideW - stride for w (complex elements)
* @param {NonNegativeInteger} offsetW - starting index for w (complex elements)
* @param {Complex128Array} VL - output: left eigenvectors (N x N)
* @param {integer} strideVL1 - first dimension stride of VL (complex elements)
* @param {integer} strideVL2 - second dimension stride of VL (complex elements)
* @param {NonNegativeInteger} offsetVL - starting index for VL (complex elements)
* @param {Complex128Array} VR - output: right eigenvectors (N x N)
* @param {integer} strideVR1 - first dimension stride of VR (complex elements)
* @param {integer} strideVR2 - second dimension stride of VR (complex elements)
* @param {NonNegativeInteger} offsetVR - starting index for VR (complex elements)
* @param {Complex128Array} WORK - workspace of at least `max(1,2*N)` complex elements; the optimum is `computeOptimalWorkSize`
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace (length >= 2*N)
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} info - 0 on success, >0 if QR failed (eigenvalues info+1:N have converged)
*/
function zgeev( jobvl, jobvr, N, A, strideA1, strideA2, offsetA, w, strideW, offsetW, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	const m = M_ZGEEV;
	const iloOut = ILO_OUT;
	const ihiOut = IHI_OUT;
	let tmp_mag, scalea, cscale, SELECT, tmp_re, tmp_im, info, iwrk = NaN;
	let scl, sv1, sv2, vv, rv, oV, k, i;

	const wantvl = ( jobvl === 'compute-vectors' );
	const wantvr = ( jobvr === 'compute-vectors' );
	// The eigenvector side, from the two flags (used only when one is set).
	const side = ( wantvl ) ? ( ( wantvr ) ? 'both' : 'left' ) : 'right';


	// Quick return
	if ( N === 0 ) {
		return 0;
	}

	// Handle N=1 case
	if ( N === 1 ) {
		const av = reinterpret( A, 0 ); // eslint-disable-line no-var
		const wv = reinterpret( w, 0 ); // eslint-disable-line no-var
		const oA1 = offsetA * 2; // eslint-disable-line no-var
		wv[ offsetW * 2 ] = av[ oA1 ];
		wv[ offsetW * 2 + 1 ] = av[ oA1 + 1 ];
		if ( wantvl ) {
			const vlv = reinterpret( VL, 0 ); // eslint-disable-line no-var
			vlv[ offsetVL * 2 ] = ONE;
			vlv[ offsetVL * 2 + 1 ] = ZERO;
		}
		if ( wantvr ) {
			const vrv = reinterpret( VR, 0 ); // eslint-disable-line no-var
			vrv[ offsetVR * 2 ] = ONE;
			vrv[ offsetVR * 2 + 1 ] = ZERO;
		}
		return 0;
	}

	// Allocate RWORK layout:
	// RWORK[ibal..ibal+N-1] = SCALE from zgebal
	// RWORK[irwork..irwork+N-1] = scratch for normalization
	const ibal = 0;
	const irwork = N;

	// Scale A if max element outside range [SMLNUM, BIGNUM]
	const DUM = DUM_ZGEEV;
	DUM[ 0 ] = 0.0;
	const anrm = zlange( 'max', N, N, A, strideA1, strideA2, offsetA, DUM, 1, 0 );
	scalea = false;
	cscale = ONE;
	if ( anrm > ZERO && anrm < SMLNUM ) {
		scalea = true;
		cscale = SMLNUM;
	} else if ( anrm > BIGNUM ) {
		scalea = true;
		cscale = BIGNUM;
	}
	if ( scalea ) {
		zlascl( 'general', 0, 0, anrm, cscale, N, N, A, strideA1, strideA2, offsetA );
	}

	// Balance the matrix (RWORK[ibal..ibal+N-1] stores the scale factors)
	zgebal( 'both', N, A, strideA1, strideA2, offsetA, iloOut, ihiOut, RWORK, strideRWork, offsetRWork + ibal * strideRWork );
	const ilo = iloOut[ 0 ]; // 1-based
	const ihi = ihiOut[ 0 ]; // 1-based

	// Reduce to upper Hessenberg form

	// WORK layout: [TAU(0..N-1), workspace(iwrk...)]
	const itau = 0;
	iwrk = itau + N;
	zgehrd( N, ilo, ihi, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork + itau * strideWork, WORK, strideWork, offsetWork + iwrk * strideWork );

	info = 0;

	if ( wantvl ) {
		// Want left eigenvectors

		// Copy Householder vectors to VL
		zlacpy( 'lower', N, N, A, strideA1, strideA2, offsetA, VL, strideVL1, strideVL2, offsetVL );

		// Generate unitary matrix in VL
		zunghr( N, ilo, ihi, VL, strideVL1, strideVL2, offsetVL, WORK, strideWork, offsetWork + itau * strideWork, WORK, strideWork, offsetWork + iwrk * strideWork );

		// Perform QR iteration, accumulating Schur vectors in VL
		iwrk = itau;
		info = zhseqr( 'schur', 'update', N, ilo, ihi, A, strideA1, strideA2, offsetA, w, strideW, offsetW, VL, strideVL1, strideVL2, offsetVL, WORK, strideWork, offsetWork + iwrk * strideWork );

		if ( wantvr ) {
			// Want both left and right eigenvectors

			// Copy Schur vectors to VR
			zlacpy( 'all', N, N, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR );
		}
	} else if ( wantvr ) {
		// Want right eigenvectors only

		// Copy Householder vectors to VR
		zlacpy( 'lower', N, N, A, strideA1, strideA2, offsetA, VR, strideVR1, strideVR2, offsetVR );

		// Generate unitary matrix in VR
		zunghr( N, ilo, ihi, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, offsetWork + itau * strideWork, WORK, strideWork, offsetWork + iwrk * strideWork );

		// Perform QR iteration, accumulating Schur vectors in VR
		iwrk = itau;
		info = zhseqr( 'schur', 'update', N, ilo, ihi, A, strideA1, strideA2, offsetA, w, strideW, offsetW, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, offsetWork + iwrk * strideWork );
	} else {
		// Compute eigenvalues only
		iwrk = itau;
		info = zhseqr( 'eigenvalues', 'none', N, ilo, ihi, A, strideA1, strideA2, offsetA, w, strideW, offsetW, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, offsetWork + iwrk * strideWork );
	}

	// If ZHSEQR failed, skip eigenvector computation
	if ( info !== 0 ) {
		// Undo scaling
		if ( scalea ) {
			zlascl( 'general', 0, 0, cscale, anrm, N - info, 1, w, strideW, strideW, offsetW + info * strideW );
			if ( info > 0 ) {
				zlascl( 'general', 0, 0, cscale, anrm, ilo - 1, 1, w, strideW, strideW, offsetW );
			}
		}
		return info;
	}

	if ( wantvl || wantvr ) {
		// Compute eigenvectors from the Schur form
		SELECT = new Uint8Array( 1 ); // unused but required by ztrevc3
		ztrevc3( side, 'backtransform', SELECT, 1, 0, N, A, strideA1, strideA2, offsetA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, N, m, WORK, strideWork, offsetWork + iwrk * strideWork, RWORK, strideRWork, offsetRWork + irwork * strideRWork );
	}

	// Normalize left eigenvectors and make largest component real
	if ( wantvl ) {
		// Undo balancing of left eigenvectors
		zgebak( 'both', 'left', N, ilo, ihi, RWORK, strideRWork, offsetRWork + ibal * strideRWork, N, VL, strideVL1, strideVL2, offsetVL );

		vv = reinterpret( VL, 0 );
		sv1 = strideVL1 * 2;
		sv2 = strideVL2 * 2;
		oV = offsetVL * 2;
		rv = RWORK;

		for ( i = 0; i < N; i++ ) {
			scl = ONE / dznrm2( N, VL, strideVL1, offsetVL + i * strideVL2 );
			zdscal( N, scl, VL, strideVL1, offsetVL + i * strideVL2 );

			// Compute squared magnitudes for each row in column i
			for ( k = 0; k < N; k++ ) {
				rv[ offsetRWork + irwork * strideRWork + k ] =
					vv[ oV + k * sv1 + i * sv2 ] * vv[ oV + k * sv1 + i * sv2 ] +
					vv[ oV + k * sv1 + i * sv2 + 1 ] * vv[ oV + k * sv1 + i * sv2 + 1 ];
			}
			k = idamax( N, RWORK, strideRWork, offsetRWork + irwork * strideRWork );

			// Tmp = conj(VL(k,i)) / sqrt(|VL(k,i)|^2)
			tmp_mag = Math.sqrt( rv[ offsetRWork + irwork * strideRWork + k ] );
			tmp_re = mixed.rdivRe( vv[ oV + k * sv1 + i * sv2 ], -vv[ oV + k * sv1 + i * sv2 + 1 ], tmp_mag );
			tmp_im = mixed.rdivIm( vv[ oV + k * sv1 + i * sv2 ], -vv[ oV + k * sv1 + i * sv2 + 1 ], tmp_mag );

			// Scale the entire column by tmp
			SCALAR.re = tmp_re;
			SCALAR.im = tmp_im;
			zscal( N, SCALAR, VL, strideVL1, offsetVL + i * strideVL2 );

			// Make the k-th element purely real
			vv[ oV + k * sv1 + i * sv2 + 1 ] = ZERO;
		}
	}

	// Normalize right eigenvectors and make largest component real
	if ( wantvr ) {
		// Undo balancing of right eigenvectors
		zgebak( 'both', 'right', N, ilo, ihi, RWORK, strideRWork, offsetRWork + ibal * strideRWork, N, VR, strideVR1, strideVR2, offsetVR );

		vv = reinterpret( VR, 0 );
		sv1 = strideVR1 * 2;
		sv2 = strideVR2 * 2;
		oV = offsetVR * 2;
		rv = RWORK;

		for ( i = 0; i < N; i++ ) {
			scl = ONE / dznrm2( N, VR, strideVR1, offsetVR + i * strideVR2 );
			zdscal( N, scl, VR, strideVR1, offsetVR + i * strideVR2 );

			// Compute squared magnitudes for each row in column i
			for ( k = 0; k < N; k++ ) {
				rv[ offsetRWork + irwork * strideRWork + k ] =
					vv[ oV + k * sv1 + i * sv2 ] * vv[ oV + k * sv1 + i * sv2 ] +
					vv[ oV + k * sv1 + i * sv2 + 1 ] * vv[ oV + k * sv1 + i * sv2 + 1 ];
			}
			k = idamax( N, RWORK, strideRWork, offsetRWork + irwork * strideRWork );

			// Tmp = conj(VR(k,i)) / sqrt(|VR(k,i)|^2)
			tmp_mag = Math.sqrt( rv[ offsetRWork + irwork * strideRWork + k ] );
			tmp_re = mixed.rdivRe( vv[ oV + k * sv1 + i * sv2 ], -vv[ oV + k * sv1 + i * sv2 + 1 ], tmp_mag );
			tmp_im = mixed.rdivIm( vv[ oV + k * sv1 + i * sv2 ], -vv[ oV + k * sv1 + i * sv2 + 1 ], tmp_mag );

			// Scale the entire column by tmp
			SCALAR.re = tmp_re;
			SCALAR.im = tmp_im;
			zscal( N, SCALAR, VR, strideVR1, offsetVR + i * strideVR2 );

			// Make the k-th element purely real
			vv[ oV + k * sv1 + i * sv2 + 1 ] = ZERO;
		}
	}

	// Undo scaling if necessary
	if ( scalea ) {
		zlascl( 'general', 0, 0, cscale, anrm, N - info, 1, w, strideW, strideW, offsetW + info * strideW );
		if ( info > 0 ) {
			zlascl( 'general', 0, 0, cscale, anrm, ilo - 1, 1, w, strideW, strideW, offsetW );
		}
	}

	return info;
}


// EXPORTS //

export default zgeev;
export { computeOptimalWorkSize };
