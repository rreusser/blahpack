/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { isOperationSide, format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Multiplies a general complex matrix by the unitary matrix Q (or its conjugate transpose) from a Hessenberg reduction, using alternative indexing semantics.
*
*   SIDE = 'L'      SIDE = 'R'
*   TRANS = 'N':    Q · C            C · Q
*   TRANS = 'C':    Qᴴ · C           C · Qᴴ
*
* where Q is a complex unitary matrix of order nq, with nq = M if
* SIDE = 'L' and nq = N if SIDE = 'R'. Q is defined as the product of
* IHI-ILO elementary reflectors, as returned by zgehrd:
*
*   Q = H(ilo) H(ilo+1) ... H(ihi-1)
*
* @param {OperationSide} side - 'left' to apply Q from left, 'right' from right
* @param {('no-transpose'|'conjugate-transpose')} trans - 'no-transpose' for Q, 'conjugate-transpose' for Q^H
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {integer} ilo - 0-based lower index from zgehrd (0 <= ilo <= ihi)
* @param {integer} ihi - 0-based upper index from zgehrd
* @param {Complex128Array} A - matrix containing reflectors from zgehrd
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Complex128Array} TAU - scalar factors of the elementary reflectors
* @param {integer} strideTAU - stride for TAU
* @param {NonNegativeInteger} offsetTAU - starting index for TAU
* @param {Complex128Array} C - input/output M-by-N matrix
* @param {integer} strideC1 - stride of the first dimension of C
* @param {integer} strideC2 - stride of the second dimension of C
* @param {NonNegativeInteger} offsetC - starting index for C
* @param {Complex128Array} WORK - workspace of length at least `max(1,N)` if `side = 'left'` and `max(1,M)` if `side = 'right'` (`nw`, complex elements); the reference's optimum is `nw*NB`, and `nw*NB + TSIZE` elements (`NB = 32`, `TSIZE = 65*64 = 4160`, the zunmqr optimum) enable the full blocked path
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @throws {TypeError} first argument must be a valid operation side
* @throws {TypeError} second argument must be one of the following: "conjugate-transpose", "no-transpose"
* @throws {RangeError} third argument must be a nonnegative integer
* @throws {RangeError} fourth argument must be a nonnegative integer
* @throws {RangeError} fifth argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, side === "left" ? M : N )`)
* @throws {RangeError} sixth argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), side === "left" ? M : N ) || ( ihi + 1 ) > ( side === "left" ? M : N )`)
* @returns {integer} info - 0 if successful
*/
function zunmhr( side, trans, M, N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len, max-params
	let need;
	if ( !isOperationSide( side ) ) {
		throw new TypeError( format( 'invalid argument. First argument must be a valid operation side. Value: `%s`.', side ) );
	}
	if ( trans !== 'conjugate-transpose' && trans !== 'no-transpose' ) {
		throw new TypeError( format( 'invalid argument. Second argument must be one of the following: "conjugate-transpose", "no-transpose". Value: `%s`.', trans ) );
	}
	if ( M < 0 ) {
		throw new RangeError( format( 'invalid argument. Third argument must be a nonnegative integer. Value: `%d`.', M ) );
	}
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. Fourth argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	if ( ( ilo + 1 ) < 1 || ( ilo + 1 ) > Math.max( 1, side === 'left' ? M : N ) ) {
		throw new RangeError( format( 'invalid argument. Fifth argument is invalid (rejected when `( ilo + 1 ) < 1 || ( ilo + 1 ) > max( 1, side === "left" ? M : N )`). Value: `%d`.', ilo ) );
	}
	if ( ( ihi + 1 ) < Math.min( ( ilo + 1 ), side === 'left' ? M : N ) || ( ihi + 1 ) > ( side === 'left' ? M : N ) ) {
		throw new RangeError( format( 'invalid argument. Sixth argument is invalid (rejected when `( ihi + 1 ) < min( ( ilo + 1 ), side === "left" ? M : N ) || ( ihi + 1 ) > ( side === "left" ? M : N )`). Value: `%d`.', ihi ) );
	}
	// The reference's minimum (LWORK >= NW, checked whenever M > 0 and N > 0, NH = ihi-ilo = 0 included); zunmqr shrinks NB, or falls back to unblocked code, to fit a shorter workspace than its optimum. M = 0 or N = 0 quick-returns in base and touches no WORK:
	if ( M > 0 && N > 0 ) {
		need = ( side === 'left' ) ? Math.max( 1, N ) : Math.max( 1, M );
		if ( !WORK || ( WORK.length - offsetWork ) < need ) {
			throw new RangeError( format( 'invalid argument. WORK array must have at least %d elements from offset %d. Provided length: %d.', need, offsetWork, ( WORK ) ? WORK.length : 0 ) );
		}
	}
	if ( strideWork !== 1 ) {
		throw new RangeError( format( 'invalid argument. `strideWork` must be 1 (only contiguous workspace is supported). Value: `%d`.', strideWork ) );
	}
	return base( side, trans, M, N, ilo, ihi, A, strideA1, strideA2, offsetA, TAU, strideTAU, offsetTAU, C, strideC1, strideC2, offsetC, WORK, strideWork, offsetWork ); // eslint-disable-line max-len
}


// EXPORTS //

export default zunmhr;
