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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { maxnum, reinterpret } from '../../../util.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zlahqr from '../../zlahqr/lib/base.js';
import zlaqr0, { computeOptimalWorkSize as zlaqr0WorkOpt } from '../../zlaqr0/lib/base.js';
import zlaset from '../../zlaset/lib/base.js';


// VARIABLES //

const CZERO = new Complex128( 0.0, 0.0 );
const CONE = new Complex128( 1.0, 0.0 );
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



// FUNCTIONS //

/**
* Returns the reference's optimal workspace length for ZHSEQR: `max( max(1,N), LWKOPT of ZLAQR0 )` (its workspace query).
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {integer} ilo - first row/column of the active block (1-based)
* @param {integer} ihi - last row/column of the active block (1-based)
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( N, ilo, ihi ) {
	return maxnum( zlaqr0WorkOpt( N, ilo, ihi ), Math.max( 1, N ) );
}


// MAIN //

/**
* Computes the eigenvalues of a complex upper Hessenberg matrix H, and
* optionally the matrices T and Z from the Schur decomposition
* H = Z · T · Zᴴ, where T is an upper triangular matrix (the Schur form)
* and Z is the unitary matrix of Schur vectors.
*
* JOB = 'E': compute eigenvalues only.
* JOB = 'S': compute eigenvalues and the Schur form T.
*
* COMPZ = 'N': no Schur vectors are computed.
* COMPZ = 'I': Z is initialized to the identity matrix and the matrix Z
*              of Schur vectors of H is returned.
* COMPZ = 'V': Z must contain a unitary matrix Q on entry, and the
*              product Q*Z is returned.
*
* ILO and IHI are 1-based indices (Fortran convention). The active block
* is H(ILO:IHI, ILO:IHI). Elements outside this block are assumed already
* upper triangular. Normally ILO=1 and IHI=N.
*
* On exit, if INFO = 0, W contains the computed eigenvalues.
* If JOB = 'S', the eigenvalues are stored in the same order as on the
* diagonal of T.
*
* INFO = 0: success.
* INFO > 0: zhseqr failed to compute all eigenvalues. Elements
*           INFO+1:IHI of W contain those eigenvalues which
*           have been successfully computed.
*
* @private
* @param {('eigenvalues'|'schur')} job - `'eigenvalues'` or `'schur'`
* @param {('none'|'initialize'|'update')} compz - `'none'`, `'initialize'`, or `'update'`
* @param {NonNegativeInteger} N - order of the matrix H
* @param {integer} ilo - first row/col of the active block (0-based)
* @param {integer} ihi - last row/col of the active block (0-based)
* @param {Complex128Array} H - upper Hessenberg matrix (N-by-N)
* @param {integer} strideH1 - stride of the first dimension of `H` (complex elements)
* @param {integer} strideH2 - stride of the second dimension of `H` (complex elements)
* @param {NonNegativeInteger} offsetH - starting index for `H` (complex elements)
* @param {Complex128Array} w - output array for eigenvalues
* @param {integer} strideW - stride length for `w` (complex elements)
* @param {NonNegativeInteger} offsetW - starting index for `w` (complex elements)
* @param {Complex128Array} Z - Schur vectors matrix (N-by-N)
* @param {integer} strideZ1 - stride of the first dimension of `Z` (complex elements)
* @param {integer} strideZ2 - stride of the second dimension of `Z` (complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `Z` (complex elements)
* @param {Complex128Array} WORK - workspace of at least `max(1,N)` complex elements (the reference's minimum); the reference's optimum is `max( max(1,N), LWKOPT of ZLAQR0 )`
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - offset for WORK
* @returns {integer} info - 0 on success, >0 if failed to converge
*/
function zhseqr( job, compz, N, ilo, ihi, H, strideH1, strideH2, offsetH, w, strideW, offsetW, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork ) {
	let info, nmin, kbot, WORKL, HL;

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

	const Hv = reinterpret( H, 0 );
	const wv = reinterpret( w, 0 );
	const sh1 = strideH1 * 2;
	const sh2 = strideH2 * 2;
	const sw = strideW * 2;
	const oH = offsetH * 2;
	const ow = offsetW * 2;

	// Extract eigenvalues of rows/cols outside [ILO, IHI] from the diagonal of H

	// ZCOPY using the diagonal stride LDH+1 in complex elements = strideH1 + strideH2
	if ( ilo > 1 ) {
		zcopy( ilo - 1, H, strideH1 + strideH2, offsetH, w, strideW, offsetW );
	}
	if ( ihi < N ) {
		zcopy( N - ihi, H, strideH1 + strideH2, offsetH + ihi * strideH1 + ihi * strideH2, w, strideW, offsetW + ihi * strideW );
	}

	// Initialize Z to identity if COMPZ = 'I'
	if ( initz ) {
		zlaset( 'all', N, N, CZERO, CONE, Z, strideZ1, strideZ2, offsetZ );
	}

	// If active block is a single element, just read off the eigenvalue
	if ( ilo === ihi ) {
		wv[ ow + ( ilo - 1 ) * sw ] = Hv[ oH + ( ilo - 1 ) * sh1 + ( ilo - 1 ) * sh2 ];
		wv[ ow + ( ilo - 1 ) * sw + 1 ] = Hv[ oH + ( ilo - 1 ) * sh1 + ( ilo - 1 ) * sh2 + 1 ];
		return 0;
	}

	// ZLAHQR/ZLAQR0 crossover point:
	nmin = ilaenv( 12, 'ZHSEQR', JOBCOMPZ[ job ][ compz ], N, ilo, ihi, Math.floor( ( WORK.length - offsetWork ) / Math.abs( strideWork ) ) );
	nmin = Math.max( NTINY, nmin );

	// For N > NMIN, use the aggressive early deflation QR algorithm (zlaqr0).
	// For small N (<= NMIN), use zlahqr (single-shift implicit QR).
	if ( N > nmin ) {
		info = zlaqr0( wantt, wantz, N, ilo - 1, ihi - 1, H, strideH1, strideH2, offsetH, w, strideW, offsetW, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork );
	} else {
		info = zlahqr( wantt, wantz, N, ilo - 1, ihi - 1, H, strideH1, strideH2, offsetH, w, strideW, offsetW, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ );

		if ( info > 0 ) {
			kbot = info;
			if ( N >= NL ) {
				info = zlaqr0( wantt, wantz, N, ilo - 1, kbot - 1, H, strideH1, strideH2, offsetH, w, strideW, offsetW, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ, WORK, strideWork, offsetWork );
			} else {
				HL = new Complex128Array( 2401 ); // NL*NL, NL=49: fixed-size local embedding matrix (caller WORK too small for the N<NL fallback)
				WORKL = new Complex128Array( 49 ); // NL=49: fixed-size local workspace for the embedded NL-problem
				zlacpy( 'all', N, N, H, strideH1, strideH2, offsetH, HL, 1, NL, 0 );
				const HLv = reinterpret( HL, 0 ); // eslint-disable-line no-var
				HLv[ ( N + ( N - 1 ) * NL ) * 2 ] = 0.0;
				HLv[ ( N + ( N - 1 ) * NL ) * 2 + 1 ] = 0.0;
				zlaset( 'all', NL, NL - N, CZERO, CZERO, HL, 1, NL, N * NL );
				info = zlaqr0( wantt, wantz, NL, ilo - 1, kbot - 1, HL, 1, NL, 0, w, strideW, offsetW, ilo - 1, ihi - 1, Z, strideZ1, strideZ2, offsetZ, WORKL, 1, 0 );
				if ( wantt || info !== 0 ) {
					zlacpy( 'all', N, N, HL, 1, NL, 0, H, strideH1, strideH2, offsetH );
				}
			}
		}
	}

	// Clean up the strictly lower triangular part of H (below subdiagonal)
	if ( ( wantt || info !== 0 ) && N > 2 ) {
		zlaset( 'lower', N - 2, N - 2, CZERO, CZERO, H, strideH1, strideH2, offsetH + 2 * strideH1 );
	}

	return info;
}


// EXPORTS //

export default zhseqr;
export { computeOptimalWorkSize };
