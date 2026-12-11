/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, no-var */

// MODULES //

import dscal from '../../../blas/dscal/lib/base.js';
import dnrm2 from '../../../blas/dnrm2/lib/base.js';
import idamax from '../../../blas/idamax/lib/base.js';
import drot from '../../../blas/drot/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dlange from '../../dlange/lib/base.js';
import dlascl from '../../dlascl/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dgebal from '../../dgebal/lib/base.js';
import dgebak from '../../dgebak/lib/base.js';
import dgehrd from '../../dgehrd/lib/base.js';
import dorghr from '../../dorghr/lib/base.js';
import dhseqr, { computeOptimalWorkSize as dhseqrWorkOpt } from '../../dhseqr/lib/base.js';
import dlartg from '../../dlartg/lib/base.js';
import dlapy2 from '../../dlapy2/lib/base.js';
import dtrevc3, { computeOptimalWorkSize as dtrevc3WorkOpt } from '../../dtrevc3/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;

// Machine constants (hoisted to module scope)
const EPS = dlamch( 'precision' );
const SMLNUM_BASE = dlamch( 'safe-minimum' );
const SMLNUM = Math.sqrt( SMLNUM_BASE ) / EPS;
const BIGNUM = ONE / SMLNUM;

// Size of dgehrd's T block, `LDT*NBMAX` (65*64): the part of dgehrd's optimum (`N*NB + TSIZE`) beyond its `N*NB` panel, which the reference driver's MAXWRK omits; the `null` allocation includes it so that dgehrd runs blocked at its full block size
const TSIZE = 4160;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const M_DGEEV = new Int32Array( 1 );
const ILO_OUT = new Int32Array( 1 );
const IHI_OUT = new Int32Array( 1 );
const C_DGEEV = new Float64Array( 1 );
const S_DGEEV = new Float64Array( 1 );
const R_DGEEV = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the reference's optimal workspace length for DGEEV (MAXWRK, its workspace query), with the reference's ILAENV block sizes for DGEHRD and DORGHR, dgehrd's `TSIZE` added, dhseqr's LWKOPT and dtrevc3's.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - whether left eigenvectors are computed
* @param {('no-vectors'|'compute-vectors')} jobvr - whether right eigenvectors are computed
* @param {NonNegativeInteger} N - order of the matrix
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( jobvl, jobvr, N ) {
	let maxwrk;
	let minwrk;
	if ( N === 0 ) {
		return 1;
	}
	maxwrk = ( 2 * N ) + ( N * ilaenv( 1, 'DGEHRD', ' ', N, 1, N, 0 ) ) + TSIZE;
	if ( jobvl === 'compute-vectors' || jobvr === 'compute-vectors' ) {
		minwrk = 4 * N;
		maxwrk = Math.max( maxwrk, ( 2 * N ) + ( ( N - 1 ) * ilaenv( 1, 'DORGHR', ' ', N, 1, N, -1 ) ) );
		maxwrk = Math.max( maxwrk, N + 1, N + dhseqrWorkOpt( N, 1, N ) );
		maxwrk = Math.max( maxwrk, N + dtrevc3WorkOpt( ( jobvl === 'compute-vectors' ) ? 'left' : 'right', 'backtransform', N ) );
	} else {
		minwrk = 3 * N;
		maxwrk = Math.max( maxwrk, N + 1, N + dhseqrWorkOpt( N, 1, N ) );
	}
	return Math.max( maxwrk, minwrk );
}


// MAIN //

/**
* Computes the eigenvalues and, optionally, the left and/or right eigenvectors
* of a real N-by-N nonsymmetric matrix A.
*
* The right eigenvector v(j) of A satisfies A · v(j) = λ(j) · v(j).
* The left eigenvector u(j) of A satisfies u(j)ᴴ · A = λ(j) · u(j)ᴴ.
*
* The computed eigenvectors are normalized to have Euclidean norm equal to 1
* and largest component real.
*
* Workspace layout (mirrors the Fortran LAPACK convention):
*
* - `work[ offsetWork + 0 .. offsetWork + N - 1 ]`   — SCALE (dgebal output)
* - `work[ offsetWork + N .. offsetWork + 2N - 1 ]`   — TAU (dgehrd/dorghr)
* - `work[ offsetWork + 2N .. ]`                      — scratch (dgehrd/dorghr blocked path)
*
* After dorghr, IWRK is reset to ITAU (offset N), so the range
* `work[ offsetWork + N .. ]` is reused for dhseqr, dtrevc3, and
* eigenvector normalization scratch. This reuse is safe because TAU is
* no longer needed after dorghr completes.
*
* Minimum workspace sizes (consistent with Fortran LAPACK):
* - eigenvalues only (jobvl='no-vectors', jobvr='no-vectors'): `max(1, 3*N)`
* - with eigenvectors (either jobvl or jobvr is 'compute-vectors'): `max(1, 4*N)`
* - optimum: the reference's MAXWRK (dgehrd, dorghr, dhseqr and dtrevc3 choose
*   their blocking from the workspace they are given)
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` or `'no-vectors'`
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` or `'no-vectors'`
* @param {NonNegativeInteger} N - order of matrix A
* @param {Float64Array} A - input matrix (N x N), overwritten on exit
* @param {integer} strideA1 - first dimension stride of A
* @param {integer} strideA2 - second dimension stride of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} WR - output: real parts of eigenvalues (length N)
* @param {integer} strideWR - stride for WR
* @param {NonNegativeInteger} offsetWR - offset for WR
* @param {Float64Array} WI - output: imaginary parts of eigenvalues (length N)
* @param {integer} strideWI - stride for WI
* @param {NonNegativeInteger} offsetWI - offset for WI
* @param {Float64Array} VL - output: left eigenvectors (N x N), not referenced if jobvl=`'no-vectors'`
* @param {integer} strideVL1 - first dimension stride of VL
* @param {integer} strideVL2 - second dimension stride of VL
* @param {NonNegativeInteger} offsetVL - offset for VL
* @param {Float64Array} VR - output: right eigenvectors (N x N), not referenced if jobvr=`'no-vectors'`
* @param {integer} strideVR1 - first dimension stride of VR
* @param {integer} strideVR2 - second dimension stride of VR
* @param {NonNegativeInteger} offsetVR - offset for VR
* @param {Float64Array} work - caller-provided workspace (see size requirements above)
* @param {integer} strideWork - stride for work (must be 1)
* @param {NonNegativeInteger} offsetWork - starting index for work
* @returns {integer} info - 0 on success, >0 if QR failed (eigenvalues info+1:N have converged)
*/
function dgeev( jobvl, jobvr, N, A, strideA1, strideA2, offsetA, WR, strideWR, offsetWR, WI, strideWI, offsetWI, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, work, strideWork, offsetWork ) { // eslint-disable-line max-params
	const m = M_DGEEV;
	const iloOut = ILO_OUT;
	const ihiOut = IHI_OUT;
	const c = C_DGEEV;
	const s = S_DGEEV;
	const r = R_DGEEV;
	let scalea, cscale, info, scl, cs, sn, k, i;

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
		WR[ offsetWR ] = A[ offsetA ];
		WI[ offsetWI ] = ZERO;
		if ( wantvl ) {
			VL[ offsetVL ] = ONE;
		}
		if ( wantvr ) {
			VR[ offsetVR ] = ONE;
		}
		return 0;
	}

	// Carve workspace sub-arrays from caller-provided `work` (mirrors Fortran layout):
	//   work[ offsetWork + 0 .. offsetWork + N - 1 ]   SCALE (dgebal output)
	//   work[ offsetWork + N .. offsetWork + 2N - 1 ]  TAU (dgehrd / dorghr)
	//   work[ offsetWork + 2N .. ]                     scratch for dgehrd blocked path
	// After dorghr completes, the TAU section is no longer needed, so dhseqr,
	// dtrevc3, and eigenvector normalization reuse work[ offsetWork + N .. ].
	const oScale = offsetWork;
	const oTau = offsetWork + N;
	const oScratch = offsetWork + 2 * N;
	const SCALE = work.subarray( oScale, oScale + N );
	const SELECT = new Uint8Array( 1 ); // unused but required by dtrevc3

	// Scale A if max element outside range [SMLNUM, BIGNUM]
	const anrm = dlange( 'max', N, N, A, strideA1, strideA2, offsetA, work, 1, offsetWork );
	scalea = false;
	cscale = 0.0;
	if ( anrm > ZERO && anrm < SMLNUM ) {
		scalea = true;
		cscale = SMLNUM;
	} else if ( anrm > BIGNUM ) {
		scalea = true;
		cscale = BIGNUM;
	}
	if ( scalea ) {
		dlascl( 'general', 0, 0, anrm, cscale, N, N, A, strideA1, strideA2, offsetA );
	}

	// Balance the matrix (Workspace: need N)
	dgebal( 'both', N, A, strideA1, strideA2, offsetA, iloOut, ihiOut, work, 1, oScale );
	const ilo = iloOut[ 0 ]; // 0-based (CONVENTIONS S12)
	const ihi = ihiOut[ 0 ];

	// Reduce to upper Hessenberg form (Workspace: need N, prefer N*NB + TSIZE;
	// scratch starts at oScratch and runs to the end of work)
	dgehrd( N, ilo, ihi, A, strideA1, strideA2, offsetA, work, 1, oTau, work, 1, oScratch );

	if ( wantvl ) {
		// Want left eigenvectors

		// Copy Householder vectors to VL
		dlacpy( 'lower', N, N, A, strideA1, strideA2, offsetA, VL, strideVL1, strideVL2, offsetVL );

		// Generate orthogonal matrix in VL
		dorghr( N, ilo, ihi, VL, strideVL1, strideVL2, offsetVL, work, 1, oTau, work, 1, oScratch );

		// After dorghr, TAU section is free; reuse work[oTau..] as scratch for dhseqr

		// (Fortran: IWRK = ITAU, LWORK - IWRK + 1 = total - N)
		info = dhseqr( 'schur', 'update', N, ilo, ihi, A, strideA1, strideA2, offsetA, WR, strideWR, offsetWR, WI, strideWI, offsetWI, VL, strideVL1, strideVL2, offsetVL, work, 1, oTau );

		if ( wantvr ) {
			// Want both left and right eigenvectors

			// Copy Schur vectors to VR
			dlacpy( 'all', N, N, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR );
		}
	} else if ( wantvr ) {
		// Want right eigenvectors only

		// Copy Householder vectors to VR
		dlacpy( 'lower', N, N, A, strideA1, strideA2, offsetA, VR, strideVR1, strideVR2, offsetVR );

		// Generate orthogonal matrix in VR
		dorghr( N, ilo, ihi, VR, strideVR1, strideVR2, offsetVR, work, 1, oTau, work, 1, oScratch );

		// After dorghr, TAU section is free; reuse work[oTau..] as scratch for dhseqr
		info = dhseqr( 'schur', 'update', N, ilo, ihi, A, strideA1, strideA2, offsetA, WR, strideWR, offsetWR, WI, strideWI, offsetWI, VR, strideVR1, strideVR2, offsetVR, work, 1, oTau );
	} else {
		// Compute eigenvalues only (Fortran: IWRK = ITAU, so scratch = work[oTau..])
		info = dhseqr( 'eigenvalues', 'none', N, ilo, ihi, A, strideA1, strideA2, offsetA, WR, strideWR, offsetWR, WI, strideWI, offsetWI, VR, strideVR1, strideVR2, offsetVR, work, 1, oTau );
	}

	// If DHSEQR failed, quit
	if ( info !== 0 ) {
		// Undo scaling if necessary before returning
		if ( scalea ) {
			dlascl( 'general', 0, 0, cscale, anrm, N - info, 1, WR, strideWR, strideWR, offsetWR + info * strideWR );
			dlascl( 'general', 0, 0, cscale, anrm, N - info, 1, WI, strideWI, strideWI, offsetWI + info * strideWI );
			if ( info > 0 ) {
				dlascl( 'general', 0, 0, cscale, anrm, ilo, 1, WR, strideWR, strideWR, offsetWR );
				dlascl( 'general', 0, 0, cscale, anrm, ilo, 1, WI, strideWI, strideWI, offsetWI );
			}
		}
		return info;
	}

	if ( wantvl || wantvr ) {
		// Compute eigenvectors from the Schur form.
		// Reuse work[oTau..] as scratch (mirrors Fortran: IWRK=ITAU, 3*N elements needed).
		dtrevc3( side, 'backtransform', SELECT, 1, 0, N, A, strideA1, strideA2, offsetA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, N, m, work, 1, oTau );
	}

	// Normalize left eigenvectors and make largest component real
	if ( wantvl ) {
		// Undo balancing of left eigenvectors
		dgebak( 'both', 'left', N, ilo, ihi, SCALE, 1, 0, N, VL, strideVL1, strideVL2, offsetVL );

		for ( i = 0; i < N; i++ ) {
			if ( WI[ offsetWI + i * strideWI ] === ZERO ) {
				// Real eigenvalue: normalize
				scl = ONE / dnrm2( N, VL, strideVL1, offsetVL + i * strideVL2 );
				dscal( N, scl, VL, strideVL1, offsetVL + i * strideVL2 );
			} else if ( WI[ offsetWI + i * strideWI ] > ZERO ) {
				// First of complex pair: normalize both columns
				scl = ONE / dlapy2(
					dnrm2( N, VL, strideVL1, offsetVL + i * strideVL2 ),
					dnrm2( N, VL, strideVL1, offsetVL + ( i + 1 ) * strideVL2 )
				);
				dscal( N, scl, VL, strideVL1, offsetVL + i * strideVL2 );
				dscal( N, scl, VL, strideVL1, offsetVL + ( i + 1 ) * strideVL2 );

				// Find the element with largest magnitude in the two columns

				// (Reuse work[oTau..oTau+N-1] as scratch, mirrors Fortran WORK(IWRK+K-1))
				for ( k = 0; k < N; k++ ) {
					work[ oTau + k ] = VL[ offsetVL + k * strideVL1 + i * strideVL2 ] * VL[ offsetVL + k * strideVL1 + i * strideVL2 ] +
						VL[ offsetVL + k * strideVL1 + ( i + 1 ) * strideVL2 ] * VL[ offsetVL + k * strideVL1 + ( i + 1 ) * strideVL2 ];
				}
				k = idamax( N, work, 1, oTau );

				// Generate rotation to make largest component real
				dlartg( VL[ offsetVL + k * strideVL1 + i * strideVL2 ], VL[ offsetVL + k * strideVL1 + ( i + 1 ) * strideVL2 ], c, s, r );
				cs = c[ 0 ];
				sn = s[ 0 ];

				drot( N, VL, strideVL1, offsetVL + i * strideVL2,
					VL, strideVL1, offsetVL + ( i + 1 ) * strideVL2, cs, sn );
				VL[ offsetVL + k * strideVL1 + ( i + 1 ) * strideVL2 ] = ZERO;
			}
		}
	}

	// Normalize right eigenvectors and make largest component real
	if ( wantvr ) {
		// Undo balancing of right eigenvectors
		dgebak( 'both', 'right', N, ilo, ihi, SCALE, 1, 0, N, VR, strideVR1, strideVR2, offsetVR );

		for ( i = 0; i < N; i++ ) {
			if ( WI[ offsetWI + i * strideWI ] === ZERO ) {
				// Real eigenvalue: normalize
				scl = ONE / dnrm2( N, VR, strideVR1, offsetVR + i * strideVR2 );
				dscal( N, scl, VR, strideVR1, offsetVR + i * strideVR2 );
			} else if ( WI[ offsetWI + i * strideWI ] > ZERO ) {
				// First of complex pair: normalize both columns
				scl = ONE / dlapy2(
					dnrm2( N, VR, strideVR1, offsetVR + i * strideVR2 ),
					dnrm2( N, VR, strideVR1, offsetVR + ( i + 1 ) * strideVR2 )
				);
				dscal( N, scl, VR, strideVR1, offsetVR + i * strideVR2 );
				dscal( N, scl, VR, strideVR1, offsetVR + ( i + 1 ) * strideVR2 );

				// Find the element with largest magnitude in the two columns

				// (Reuse work[oTau..oTau+N-1] as scratch, mirrors Fortran WORK(IWRK+K-1))
				for ( k = 0; k < N; k++ ) {
					work[ oTau + k ] = VR[ offsetVR + k * strideVR1 + i * strideVR2 ] * VR[ offsetVR + k * strideVR1 + i * strideVR2 ] +
						VR[ offsetVR + k * strideVR1 + ( i + 1 ) * strideVR2 ] * VR[ offsetVR + k * strideVR1 + ( i + 1 ) * strideVR2 ];
				}
				k = idamax( N, work, 1, oTau );

				// Generate rotation to make largest component real
				dlartg( VR[ offsetVR + k * strideVR1 + i * strideVR2 ], VR[ offsetVR + k * strideVR1 + ( i + 1 ) * strideVR2 ], c, s, r );
				cs = c[ 0 ];
				sn = s[ 0 ];

				drot( N, VR, strideVR1, offsetVR + i * strideVR2,
					VR, strideVR1, offsetVR + ( i + 1 ) * strideVR2, cs, sn );
				VR[ offsetVR + k * strideVR1 + ( i + 1 ) * strideVR2 ] = ZERO;
			}
		}
	}

	// Undo scaling if necessary
	if ( scalea ) {
		dlascl( 'general', 0, 0, cscale, anrm, N - info, 1, WR, strideWR, strideWR, offsetWR + info * strideWR );
		dlascl( 'general', 0, 0, cscale, anrm, N - info, 1, WI, strideWI, strideWI, offsetWI + info * strideWI );
		if ( info > 0 ) {
			dlascl( 'general', 0, 0, cscale, anrm, ilo, 1, WR, strideWR, strideWR, offsetWR );
			dlascl( 'general', 0, 0, cscale, anrm, ilo, 1, WI, strideWI, strideWI, offsetWI );
		}
	}

	return info;
}


// EXPORTS //

export default dgeev;
export { computeOptimalWorkSize };
