/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Computes for a pair of N-by-N real nonsymmetric matrices (A,B) the generalized eigenvalues, and optionally, the left and/or right generalized eigenvectors.
*
* @param {('none'|'permute'|'scale'|'both')} balanc - balancing option (`'none'`, `'permute'`, `'scale'`, or `'both'`)
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` or `'no-vectors'`
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` or `'no-vectors'`
* @param {('none'|'eigenvalues'|'right-vectors'|'both')} sense - reciprocal condition numbers to compute (`'none'`, `'eigenvalues'`, `'right-vectors'`, or `'both'`)
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {Float64Array} A - input matrix A (N x N), overwritten on exit
* @param {integer} strideA1 - first dimension stride of A
* @param {integer} strideA2 - second dimension stride of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - input matrix B (N x N), overwritten on exit
* @param {integer} strideB1 - first dimension stride of B
* @param {integer} strideB2 - second dimension stride of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} ALPHAR - output: real parts of alpha (length N)
* @param {integer} strideALPHAR - stride for ALPHAR
* @param {NonNegativeInteger} offsetALPHAR - offset for ALPHAR
* @param {Float64Array} ALPHAI - output: imaginary parts of alpha (length N)
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - offset for ALPHAI
* @param {Float64Array} BETA - output: beta values (length N)
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - offset for BETA
* @param {Float64Array} VL - output: left eigenvectors (N x N)
* @param {integer} strideVL1 - first dimension stride of VL
* @param {integer} strideVL2 - second dimension stride of VL
* @param {NonNegativeInteger} offsetVL - offset for VL
* @param {Float64Array} VR - output: right eigenvectors (N x N)
* @param {integer} strideVR1 - first dimension stride of VR
* @param {integer} strideVR2 - second dimension stride of VL
* @param {NonNegativeInteger} offsetVR - offset for VR
* @param {Int32Array} ilo - output (length-1 array): `ilo` (0-based)
* @param {Int32Array} ihi - output (length-1 array): iLO and IHI are integer values such that on exit A(i,j) = 0 and B(i,j) = 0 if i > j and j = 0,...,ilo-1 or i = ihi+1,...,N-1 (0-based)
* @param {Float64Array} LSCALE - output: permutation/scaling factors (length N); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideLSCALE - stride for LSCALE
* @param {NonNegativeInteger} offsetLSCALE - offset for LSCALE
* @param {Float64Array} RSCALE - output: permutation/scaling factors (length N); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideRSCALE - stride for RSCALE
* @param {NonNegativeInteger} offsetRSCALE - offset for RSCALE
* @param {Float64Array} abnrm - output (length-1 array): the one-norm of the balanced matrix A
* @param {Float64Array} bbnrm - output (length-1 array): the one-norm of the balanced matrix B
* @param {Float64Array} RCONDE - output: reciprocal condition numbers of eigenvalues (length N)
* @param {integer} strideRCONDE - stride for RCONDE
* @param {NonNegativeInteger} offsetRCONDE - offset for RCONDE
* @param {Float64Array} RCONDV - output: reciprocal condition numbers of right eigenvectors (length N)
* @param {integer} strideRCONDV - stride for RCONDV
* @param {NonNegativeInteger} offsetRCONDV - offset for RCONDV
* @param {Float64Array} work - real workspace of length at least `2*N` if `balanc` is 'none' or 'permute' and no eigenvectors are computed, else `6*N`; at least `10*N` if `sense` is 'eigenvalues' or 'both'; at least `2*N*(N+4)+16` if `sense` is 'right-vectors' or 'both' (all at least 1). For optimal performance at least `max( minimum, N + N*NB + TSIZE )` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N + N*NB` with the dormqr optimum's T part, which enables the blocked QR steps
* @param {integer} strideWork - stride for work (must be 1)
* @param {NonNegativeInteger} offsetWork - starting index for work
* @param {Int32Array} iwork - integer workspace of length max(1,N+6); not referenced when sense='none' or 'eigenvalues'
* @param {integer} strideIwork - stride for iwork (must be 1)
* @param {NonNegativeInteger} offsetIwork - starting index for iwork
* @param {Uint8Array} bwork - logical workspace of length max(1,N); not referenced when sense='none'
* @param {integer} strideBwork - stride for bwork (must be 1)
* @param {NonNegativeInteger} offsetBwork - starting index for bwork
* @throws {TypeError} first argument must be one of the following: "both", "none", "permute", "scale"
* @throws {TypeError} second argument must be one of the following: "no-vectors", "compute-vectors"
* @throws {TypeError} third argument must be one of the following: "no-vectors", "compute-vectors"
* @throws {TypeError} fourth argument must be one of the following: "both", "eigenvalues", "none", "right-vectors"
* @throws {RangeError} fifth argument must be a nonnegative integer
* @throws {TypeError} invalid balanc value
* @throws {TypeError} invalid jobvl value
* @throws {TypeError} invalid jobvr value
* @throws {TypeError} invalid sense value
* @throws {RangeError} N must be a nonnegative integer
* @throws {RangeError} work array must be large enough
* @throws {RangeError} iwork array must be large enough
* @throws {RangeError} bwork array must be large enough
* @returns {integer} status code (0 = success)
*/
function dggevx( balanc, jobvl, jobvr, sense, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, ilo, ihi, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, abnrm, bbnrm, RCONDE, strideRCONDE, offsetRCONDE, RCONDV, strideRCONDV, offsetRCONDV, work, strideWork, offsetWork, iwork, strideIwork, offsetIwork, bwork, strideBwork, offsetBwork ) { // eslint-disable-line max-params
	let minWork, minIwork, minBwork;

	if ( balanc !== 'both' && balanc !== 'none' && balanc !== 'permute' && balanc !== 'scale' ) {
		throw new TypeError( format( 'invalid argument. First argument must be one of the following: "both", "none", "permute", "scale". Value: `%s`.', balanc ) );
	}
	if ( jobvl !== 'no-vectors' && jobvl !== 'compute-vectors' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "no-vectors", "compute-vectors". Value: `%s`.', jobvl ) );
	}
	if ( jobvr !== 'no-vectors' && jobvr !== 'compute-vectors' ) {
		throw new TypeError( format( 'invalid argument. Third argument must be one of the following: "no-vectors", "compute-vectors". Value: `%s`.', jobvr ) );
	}
	if ( sense !== 'both' && sense !== 'eigenvalues' && sense !== 'none' && sense !== 'right-vectors' ) {
		throw new TypeError( format( 'invalid argument. Fourth argument must be one of the following: "both", "eigenvalues", "none", "right-vectors". Value: `%s`.', sense ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fifth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	// Quick return for an empty problem: no workspace is required, so return
	// before asserting work/iwork/bwork sizes (base quick-returns for N=0).
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	if ( strideIwork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideIwork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideIwork ) );
	}
	if ( strideBwork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideBwork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideBwork ) );
	}
	if ( N === 0 ) {
		return base( balanc, jobvl, jobvr, sense, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, ilo, ihi, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, abnrm, bbnrm, RCONDE, strideRCONDE, offsetRCONDE, RCONDV, strideRCONDV, offsetRCONDV, work, strideWork, offsetWork, iwork, strideIwork, offsetIwork, bwork, strideBwork, offsetBwork );
	}

	const wantse = ( sense === 'eigenvalues' );
	const wantsv = ( sense === 'right-vectors' );
	const wantsb = ( sense === 'both' );

	// The reference's minimum (DGGEVX's MINWRK):
	if ( ( balanc === 'none' || balanc === 'permute' ) && jobvl !== 'compute-vectors' && jobvr !== 'compute-vectors' ) {
		minWork = 2 * N;
	} else {
		minWork = 6 * N;
	}
	if ( wantse || wantsb ) {
		minWork = 10 * N;
	}
	if ( wantsv || wantsb ) {
		minWork = Math.max( minWork, ( 2 * N * ( N + 4 ) ) + 16 );
	}
	if ( ( work.length - offsetWork ) < minWork ) {
		throw new RangeError( format( 'invalid argument. Work array must have at least %d elements from offset %d. Provided length: %d.', minWork, offsetWork, work.length ) );
	}

	// The reference declares IWORK( N+6 ) and BWORK( N ), on every path
	// (CONVENTIONS W3; ticket 0107), though it references IWORK only for
	// sense 'right-vectors'/'both' and BWORK only for sense != 'none'.
	minIwork = N + 6;
	if ( !iwork || ( iwork.length - offsetIwork ) < minIwork ) {
		throw new RangeError( format( 'invalid argument. IWORK array must have at least %d elements from offset %d. Provided length: %d.', minIwork, offsetIwork, ( iwork ) ? iwork.length : 0 ) );
	}
	minBwork = N;
	if ( !bwork || ( bwork.length - offsetBwork ) < minBwork ) {
		throw new RangeError( format( 'invalid argument. BWORK array must have at least %d elements from offset %d. Provided length: %d.', minBwork, offsetBwork, ( bwork ) ? bwork.length : 0 ) );
	}

	return base( balanc, jobvl, jobvr, sense, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, ilo, ihi, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, abnrm, bbnrm, RCONDE, strideRCONDE, offsetRCONDE, RCONDV, strideRCONDV, offsetRCONDV, work, strideWork, offsetWork, iwork, strideIwork, offsetIwork, bwork, strideBwork, offsetBwork );
}


// EXPORTS //

export default dggevx;
