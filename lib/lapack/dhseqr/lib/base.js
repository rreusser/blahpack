/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements */

// MODULES //

import { maxnum } from '../../../util.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlahqr from '../../dlahqr/lib/base.js';
import dlaqr0, { computeOptimalWorkSize as dlaqr0WorkOpt } from '../../dlaqr0/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const ZERO = 0.0;
const ONE = 1.0;
const NTINY = 15;
const NL = 49;

// The reference's `JOB( : 1 ) // COMPZ( : 1 )`, by JS option:
const JOBCOMPZ = {
	'eigenvalues': {
		'none': 'EN',
		'initialize': 'EI',
		'update': 'EV'
	},
	'schur': {
		'none': 'SN',
		'initialize': 'SI',
		'update': 'SV'
	}
};

// Use the aggressive-early-deflation path (dlaqr0 -> dlaqr3/dlaqr4/dlaqr5)

// For N > NMIN. This was disabled while dlaqr23impl's spike-reflection

// Copied the first column of V instead of its first row (DCOPY stride bug,

// Only triggered with deflation + ns>1 + V aliased into H); fixed in

// lib/lapack/dlaqr2. Verified vs reference Fortran DLAQR0.
const USE_DLAQR0 = true;



// FUNCTIONS //

/**
* Returns the reference's optimal workspace length for DHSEQR: `max( max(1,N), LWKOPT of DLAQR0 )` (its workspace query).
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} ilo - first row/column of the active block (1-based)
* @param {integer} ihi - last row/column of the active block (1-based)
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( N, ilo, ihi ) {
	return maxnum( Math.max( 1, N ), dlaqr0WorkOpt( N, ilo, ihi ) );
}


// MAIN //

/**
* Computes the eigenvalues of a real upper Hessenberg matrix H, and
* optionally the matrices T and Z from the Schur decomposition
* H = Z · T · Zᵀ, where T is an upper quasi-triangular matrix (the
* Schur form) and Z is the orthogonal matrix of Schur vectors.
*
* JOB = 'E': compute eigenvalues only.
* JOB = 'S': compute eigenvalues and the Schur form T.
*
* COMPZ = 'N': no Schur vectors are computed.
* COMPZ = 'I': Z is initialized to the identity matrix and the matrix Z
*              of Schur vectors of H is returned.
* COMPZ = 'V': Z must contain an orthogonal matrix Q on entry, and the
*              product Q*Z is returned.
*
* ILO and IHI are 1-based indices (Fortran convention). The active block
* is H(ILO:IHI, ILO:IHI). Elements outside this block are assumed already
* upper triangular. Normally ILO=1 and IHI=N.
*
* On exit, if INFO = 0, WR and WI contain the real and imaginary parts
* of the computed eigenvalues. Complex eigenvalues occur in conjugate
* pairs in consecutive entries. If JOB = 'S', the eigenvalues are stored
* in the same order as on the diagonal of T.
*
* INFO = 0: success.
* INFO > 0: dhseqr failed to compute all eigenvalues. Elements
*           INFO+1:IHI of WR and WI contain those eigenvalues which
*           have been successfully computed.
*
* @private
* @param {('eigenvalues'|'schur')} job - `'eigenvalues'` or `'schur'`
* @param {('none'|'initialize'|'update')} compz - `'none'`, `'initialize'`, or `'update'`
* @param {NonNegativeInteger} N - order of the matrix H
* @param {integer} ilo - first row/col of the active block (0-based)
* @param {integer} ihi - last row/col of the active block (0-based)
* @param {Float64Array} H - upper Hessenberg matrix (N-by-N)
* @param {integer} strideH1 - stride of the first dimension of `H`
* @param {integer} strideH2 - stride of the second dimension of `H`
* @param {NonNegativeInteger} offsetH - starting index for `H`
* @param {Float64Array} WR - output array for real parts of eigenvalues
* @param {integer} strideWR - stride length for `WR`
* @param {NonNegativeInteger} offsetWR - starting index for `WR`
* @param {Float64Array} WI - output array for imaginary parts of eigenvalues
* @param {integer} strideWI - stride length for `WI`
* @param {NonNegativeInteger} offsetWI - starting index for `WI`
* @param {Float64Array} Z - Schur vectors matrix (N-by-N)
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Float64Array} work - caller-provided workspace array of at least `max(1,N)` elements (the reference's minimum); the reference's optimum is `max( max(1,N), LWKOPT of DLAQR0 )`
* @param {integer} strideWork - stride length for `work`
* @param {NonNegativeInteger} offsetWork - starting index for `work`
* @returns {integer} info - 0 on success, >0 if failed to converge
*/
function dhseqr( job, compz, N, ilo, ihi, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, Z, strideZ1, strideZ2, offsetZ, work, strideWork, offsetWork ) { // eslint-disable-line max-params
	let workl, nmin, info, kbot, HL, i;

	// ilo and ihi are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	ilo += 1;
	ihi += 1;

	// Decode parameters
	const wantt = ( job === 'schur' );
	const initz = ( compz === 'initialize' );
	const wantz = initz || ( compz === 'update' );

	// Quick return if N = 0
	if ( N === 0 ) {
		return 0;
	}

	// Extract eigenvalues of rows/cols outside [ILO, IHI] from the diagonal of H
	for ( i = 0; i < ilo - 1; i++ ) {
		WR[ offsetWR + ( i * strideWR ) ] = H[ offsetH + ( i * strideH1 ) + ( i * strideH2 ) ];
		WI[ offsetWI + ( i * strideWI ) ] = ZERO;
	}
	for ( i = ihi; i < N; i++ ) {
		WR[ offsetWR + ( i * strideWR ) ] = H[ offsetH + ( i * strideH1 ) + ( i * strideH2 ) ];
		WI[ offsetWI + ( i * strideWI ) ] = ZERO;
	}

	// Initialize Z to identity if COMPZ = 'I'
	if ( initz ) {
		dlaset( 'all', N, N, ZERO, ONE, Z, strideZ1, strideZ2, offsetZ );
	}

	// If active block is a single element, just read off the eigenvalue
	if ( ilo === ihi ) {
		WR[ offsetWR + ( ( ilo - 1 ) * strideWR ) ] = H[ offsetH + ( ( ilo - 1 ) * strideH1 ) + ( ( ilo - 1 ) * strideH2 ) ];
		WI[ offsetWI + ( ( ilo - 1 ) * strideWI ) ] = ZERO;
		return 0;
	}

	// DLAHQR/DLAQR0 crossover point:
	nmin = ilaenv( 12, 'DHSEQR', JOBCOMPZ[ job ][ compz ], N, ilo, ihi, Math.floor( ( work.length - offsetWork ) / Math.abs( strideWork ) ) );
	nmin = Math.max( NTINY, nmin );

	// For N > NMIN, use the aggressive early deflation QR algorithm (dlaqr0).

	// For small N (<= NMIN), use dlahqr (double-shift implicit QR).
	if ( USE_DLAQR0 && N > nmin ) {
		// Large matrix: use dlaqr0 directly with caller-provided workspace.
		info = dlaqr0( wantt, wantz, N, ilo - 1, ihi - 1, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ, work, strideWork, offsetWork );
	} else {
		// Small matrix: use dlahqr
		info = dlahqr( wantt, wantz, N, ilo - 1, ihi - 1, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ );

		if ( info > 0 ) {
			// Dlahqr failed to converge. KBOT = INFO is the last converged index.
			// Try again with dlaqr0 on the unconverged block.
			kbot = info;

			if ( N >= NL ) {
				// Matrix is big enough to use dlaqr0 directly with caller's workspace
				info = dlaqr0( wantt, wantz, N, ilo - 1, kbot - 1, H, strideH1, strideH2, offsetH, WR, strideWR, offsetWR, WI, strideWI, offsetWI, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ, work, strideWork, offsetWork );
			} else {
				// Matrix is smaller than NL — embed in an NL-by-NL scratch matrix
				// to give dlaqr0 more room to work. HL mirrors the reference
				// Fortran local array HL(NL,NL): it is a FIXED-size (NL=49)
				// algorithm-internal temporary — NOT caller-owned, problem-scaled
				// workspace — so it is allocated here with a bare literal size
				// (49*49 = 2401), the fixed-bookkeeping form. A fresh, zero-filled
				// buffer each call preserves the reference behavior exactly (this
				// rare-failure path only runs when N < NL and dlahqr fails).
				HL = new Float64Array( 2401 );

				// Copy H into HL (column-major, stride = NL)
				dlacpy( 'all', N, N, H, strideH1, strideH2, offsetH, HL, 1, NL, 0 );

				// Zero out HL(N+1, N) — the subdiagonal just below the copied block

				// (Fortran: HL(N+1, N) = 0; 0-based: HL[N + (N-1)*NL] = 0)
				HL[ N + ( ( N - 1 ) * NL ) ] = ZERO;

				// Zero the columns beyond N
				dlaset( 'all', NL, NL - N, ZERO, ZERO, HL, 1, NL, N * NL );

				// Run dlaqr0 on the embedded matrix using a small local buffer.
				// This mirrors the reference Fortran local array WORKL(NL): a
				// FIXED-size (NL=49) internal scratch buffer, not caller-owned
				// workspace. The caller's `work` may be smaller than NL when
				// N < NL, so — as the reference does — a dedicated NL-element
				// buffer is allocated here with a bare literal size (49), the
				// fixed-bookkeeping form.
				workl = new Float64Array( 49 );
				info = dlaqr0( wantt, wantz, NL, ilo - 1, kbot - 1, HL, 1, NL, 0, WR, strideWR, offsetWR, WI, strideWI, offsetWI, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ, workl, 1, 0 );

				// Copy the result back to H if needed
				if ( wantt || info !== 0 ) {
					dlacpy( 'all', N, N, HL, 1, NL, 0, H, strideH1, strideH2, offsetH );
				}
			}
		}
	}

	// Clean up the strictly lower triangular part of H (below subdiagonal)
	// To ensure proper Schur form
	if ( ( wantt || info !== 0 ) && N > 2 ) {
		dlaset( 'lower', N - 2, N - 2, ZERO, ZERO, H, strideH1, strideH2, offsetH + ( 2 * strideH1 ) + ( 0 * strideH2 ) );
	}

	return info;
}


// EXPORTS //

export default dhseqr;
export { computeOptimalWorkSize };
