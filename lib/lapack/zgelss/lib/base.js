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

import { reinterpret, maxnum } from '../../../util.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zgeqrf from '../../zgeqrf/lib/base.js';
import zunmqr from '../../zunmqr/lib/base.js';
import zgelqf from '../../zgelqf/lib/base.js';
import zunmlq from '../../zunmlq/lib/base.js';
import zgebrd from '../../zgebrd/lib/base.js';
import zunmbr from '../../zunmbr/lib/base.js';
import zungbr from '../../zungbr/lib/base.js';
import zbdsqr from '../../zbdsqr/lib/base.js';
import zlacpy from '../../zlacpy/lib/base.js';
import zlascl from '../../zlascl/lib/base.js';
import zlaset from '../../zlaset/lib/base.js';
import zlange from '../../zlange/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dlascl from '../../dlascl/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import zgemm from '../../../blas/zgemm/lib/base.js';
import zgemv from '../../../blas/zgemv/lib/base.js';
import zcopy from '../../../blas/zcopy/lib/base.js';
import zdrscl from '../../zdrscl/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

// The reference ZUNMQR/ZUNMLQ's PARAMETERs NBMAX = 64 and LDT = NBMAX + 1, whose T block TSIZE = LDT*NBMAX enters ZUNMLQ's workspace query:
const NBMAX = 64;
const TSIZE = ( NBMAX + 1 ) * NBMAX;
const CZERO = new Complex128( 0.0, 0.0 );
const CONE = new Complex128( 1.0, 0.0 );

const DUM = new Complex128Array( 1 ); // scratch, zeroed where it was allocated


// MAIN //

/**
* Solves overdetermined or underdetermined systems for general matrices.
*
* minimize 2-norm(|| b - A*x ||)
*
* using the singular value decomposition (SVD) of A. A is an M-by-N matrix
* which may be rank-deficient.
*
* Several right hand side vectors b and solution vectors x can be handled
* in a single call; they are stored as the columns of the M-by-NRHS right
* hand side matrix B and the N-by-NRHS solution matrix X.
*
* The effective rank of A is determined by treating as zero those singular
* values which are less than RCOND times the largest singular value.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {NonNegativeInteger} nrhs - number of right hand sides (columns of B)
* @param {Complex128Array} A - M-by-N matrix, overwritten on exit
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (in complex elements)
* @param {Complex128Array} B - on entry, M-by-NRHS (or max(M,N)-by-NRHS) RHS matrix;
* on exit, N-by-NRHS solution matrix (rows max(M,N)+1..N zeroed if M < N)
* @param {integer} strideB1 - stride of the first dimension of B (in complex elements)
* @param {integer} strideB2 - stride of the second dimension of B (in complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (in complex elements)
* @param {Float64Array} S - output array of singular values in decreasing order (length min(M,N))
* @param {integer} strideS - stride length for S
* @param {NonNegativeInteger} offsetS - starting index for S
* @param {number} rcond - used to determine the effective rank of A.
* Singular values S(i) <= RCOND*S(1) are treated as zero.
* If RCOND < 0, machine precision is used instead.
* @param {Int32Array} rank - output array; rank[0] set to the effective rank of A
* @param {Complex128Array} WORK - caller-owned complex workspace; base.js never
* allocates. Its length from `offsetWork` is LWORK (it selects the code path
* and the callees' block sizes); the minimum is the reference's MINWRK,
* `computeMinWorkSize(M,N,nrhs)` (`2*min(M,N) + max(M,N,nrhs)`), and the
* reference's MAXWRK, `computeWorkSize(M,N,nrhs)`, enables the LQ-first path (N >> M) and the blocked callees.
* @param {integer} strideWork - stride length for WORK (in complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (in complex elements)
* @param {Float64Array} RWORK - caller-owned real workspace; base.js never
* allocates. Minimum length is `max(1, 5*min(M,N))`.
* @param {integer} strideRWork - stride length for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @returns {integer} info - 0 if successful, >0 if ZBDSQR did not converge
*/
function zgelss( M, N, nrhs, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, S, strideS, offsetS, rcond, rank, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork ) {
	let irwork, ldwork, iascl, ibscl, itauq, itaup, iwork, chunk, info, itau;
	let thr, mm, ie, il, bl, i;

	// Rebase the caller's workspace so the reference's 1-based pointers (ITAU, IE, IWORK, ... starting at WORK(1)) can be used as 0-based indices; a view, not an allocation.
	WORK = WORK.subarray( offsetWork );
	offsetWork = 0;

	const minmn = Math.min( M, N );
	const maxmn = Math.max( M, N );
	const mnthr = ilaenv( 6, 'ZGELSS', ' ', M, N, nrhs, -1 );

	// Quick return if dimensions are zero
	if ( M === 0 || N === 0 ) {
		rank[ 0 ] = 0;
		return 0;
	}

	// LWORK is the caller's buffer: the number of complex elements available from `offsetWork` (WORK was rebased above). As in the reference, it drives the path and blocking choices (all paths compute the same solution; a larger workspace merely enables faster ones).
	const lwork = WORK.length;

	// Get machine parameters
	const eps = dlamch( 'precision' );
	const sfmin = dlamch( 'safe-minimum' );
	const smlnum = sfmin / eps;
	const bignum = 1.0 / smlnum;

	// DUM is a dummy complex array for zbdsqr (unused VT/U matrix when ncvt=0 or nru=0)
	reinterpret( DUM, 0 ).fill( 0.0 );

	// Scale A if max element is outside [smlnum, bignum]
	const anrm = zlange( 'max', M, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, offsetRWork );
	iascl = 0;
	if ( anrm > 0.0 && anrm < smlnum ) {
		// Scale matrix norm up to smlnum
		zlascl( 'general', 0, 0, anrm, smlnum, M, N, A, strideA1, strideA2, offsetA );
		iascl = 1;
	} else if ( anrm > bignum ) {
		// Scale matrix norm down to bignum
		zlascl( 'general', 0, 0, anrm, bignum, M, N, A, strideA1, strideA2, offsetA );
		iascl = 2;
	} else if ( anrm === 0.0 ) {
		// Matrix all zero. Return zero solution.
		zlaset( 'all', maxmn, nrhs, CZERO, CZERO, B, strideB1, strideB2, offsetB );
		dlaset( 'all', minmn, 1, 0.0, 0.0, S, strideS, strideS, offsetS );
		rank[ 0 ] = 0;
		return 0;
	}

	// Scale B
	const bnrm = zlange( 'max', M, nrhs, B, strideB1, strideB2, offsetB, RWORK, strideRWork, offsetRWork );
	ibscl = 0;
	if ( bnrm > 0.0 && bnrm < smlnum ) {
		// Scale matrix norm up to smlnum
		zlascl( 'general', 0, 0, bnrm, smlnum, M, nrhs, B, strideB1, strideB2, offsetB );
		ibscl = 1;
	} else if ( bnrm > bignum ) {
		// Scale matrix norm down to bignum
		zlascl( 'general', 0, 0, bnrm, bignum, M, nrhs, B, strideB1, strideB2, offsetB );
		ibscl = 2;
	}

	// ==========================================
	// Path 1: M >= N
	// ==========================================
	if ( M >= N ) {
		mm = M;
		if ( M >= mnthr ) {
			// Path 1a: M >> N — QR factorization first to reduce to N-by-N
			mm = N;
			itau = 0;       // TAU starts at WORK[0], length N (complex)
			iwork = itau + N;

			// Compute A = Q * R
			zgeqrf( M, N, A, strideA1, strideA2, offsetA, WORK, 1, itau, WORK, 1, iwork );

			// Multiply B := Q^H * B
			zunmqr( 'left', 'conjugate-transpose', M, nrhs, N, A, strideA1, strideA2, offsetA, WORK, 1, itau, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

			// Zero out below-diagonal of R
			if ( N > 1 ) {
				zlaset( 'lower', N - 1, N - 1, CZERO, CZERO, A, strideA1, strideA2, offsetA + strideA1 );
			}
		}

		// Real workspace for bidiagonal off-diagonal
		ie = 0;                      // E in RWORK[0..N-1] (real)

		// Complex workspace for TAUQ, TAUP
		itauq = 0;                   // TAUQ at WORK[0], length N (complex)
		itaup = itauq + N;           // TAUP at WORK[N], length N (complex)
		iwork = itaup + N;           // scratch after TAUP

		// Bidiagonal reduction: A = Q_b * B_bd * P_b^H (of the mm-by-N matrix)
		zgebrd( mm, N, A, strideA1, strideA2, offsetA, S, strideS, offsetS, RWORK, strideRWork, offsetRWork + ie, WORK, 1, itauq, WORK, 1, itaup, WORK, 1, iwork );

		// Multiply B by conjugate-transpose of left bidiagonal transformation: B := Q_b^H * B
		zunmbr( 'apply-Q', 'left', 'conjugate-transpose', mm, nrhs, N, A, strideA1, strideA2, offsetA, WORK, 1, itauq, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

		// Generate right bidiagonal transformation: P_b^H stored in A
		zungbr( 'apply-P', N, N, N, A, strideA1, strideA2, offsetA, WORK, 1, itaup, WORK, 1, iwork );
		irwork = ie + N;

		// Compute SVD of bidiagonal: S = singular values, A = P_b^H (right singular vectors)

		// B is multiplied by Q_b^H on the left
		info = zbdsqr( 'upper', N, N, 0, nrhs, S, strideS, offsetS, RWORK, strideRWork, offsetRWork + ie, A, strideA1, strideA2, offsetA, DUM, 1, 1, 0, B, strideB1, strideB2, offsetB, RWORK, strideRWork, offsetRWork + irwork );
		if ( info !== 0 ) {
			rank[ 0 ] = 0;
			return info;
		}

		// Threshold for rank determination
		thr = maxnum( rcond * S[ offsetS ], sfmin );
		if ( rcond < 0.0 ) {
			thr = maxnum( eps * S[ offsetS ], sfmin );
		}
		rank[ 0 ] = 0;
		for ( i = 0; i < N; i++ ) {
			if ( S[ offsetS + (i * strideS) ] > thr ) {
				// Scale the corresponding row of B by 1/S(i)
				zdrscl( nrhs, S[ offsetS + (i * strideS) ], B, strideB2, offsetB + (i * strideB1) );
				rank[ 0 ] += 1;
			} else {
				// Zero out the corresponding row of B
				zlaset( 'all', 1, nrhs, CZERO, CZERO, B, strideB1, strideB2, offsetB + (i * strideB1) );
			}
		}

		// Multiply by right singular vectors: X = V^H^T * (Sigma^+ * Q_b^H * B)
		// A now contains V^H (the right singular vectors in rows), so X = A^H * B
		if ( lwork >= maxmn * nrhs && nrhs > 1 ) { // reference: LWORK >= LDB*NRHS, with LDB = max(M,N) the row extent of B (never a stride)
			zgemm( 'conjugate-transpose', 'no-transpose', N, nrhs, N, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, CZERO, WORK, 1, N, 0 );
			zlacpy( 'all', N, nrhs, WORK, 1, N, 0, B, strideB1, strideB2, offsetB );
		} else if ( nrhs > 1 ) {
			chunk = Math.max( 1, Math.floor( lwork / N ) );
			for ( i = 0; i < nrhs; i += chunk ) {
				bl = Math.min( nrhs - i, chunk );
				zgemm( 'conjugate-transpose', 'no-transpose', N, bl, N, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + (i * strideB2), CZERO, WORK, 1, N, 0 );
				zlacpy( 'all', N, bl, WORK, 1, N, 0, B, strideB1, strideB2, offsetB + (i * strideB2) );
			}
		} else if ( nrhs === 1 ) {
			zgemv( 'conjugate-transpose', N, N, CONE, A, strideA1, strideA2, offsetA, B, strideB1, offsetB, CZERO, WORK, 1, 0 );
			zcopy( N, WORK, 1, 0, B, strideB1, offsetB );
		}
	} else if ( N >= mnthr && lwork >= (3 * M) + (M * M) + Math.max( M, nrhs, N - (2 * M) ) ) {
		// ==========================================
		// Path 2a: N >> M — LQ factorization with workspace copy
		// ==========================================
		ldwork = M;

		itau = 0;        // TAU starts at WORK[0], length M (complex)
		iwork = M;       // scratch after TAU

		// Compute A = L * Q
		zgelqf( M, N, A, strideA1, strideA2, offsetA, WORK, 1, itau, WORK, 1, iwork );

		il = iwork; // IL: copy of L starts here, ldwork-by-M stored column-major

		// Copy L into workspace and zero it in A
		zlacpy( 'lower', M, M, A, strideA1, strideA2, offsetA, WORK, 1, ldwork, il );
		zlaset( 'upper', M - 1, M - 1, CZERO, CZERO, WORK, 1, ldwork, il + ldwork );

		// Real workspace for bidiagonal off-diagonal
		ie = 0;

		// Complex workspace for TAUQ, TAUP
		itauq = il + (ldwork * M);
		itaup = itauq + M;
		iwork = itaup + M;

		// Bidiagonal reduction of L (M-by-M)
		zgebrd( M, M, WORK, 1, ldwork, il, S, strideS, offsetS, RWORK, strideRWork, offsetRWork + ie, WORK, 1, itauq, WORK, 1, itaup, WORK, 1, iwork );

		// Multiply B by conjugate-transpose of left bidiagonal transformation: B := Q_b^H * B
		zunmbr( 'apply-Q', 'left', 'conjugate-transpose', M, nrhs, M, WORK, 1, ldwork, il, WORK, 1, itauq, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

		// Generate right bidiagonal transformation of L
		zungbr( 'apply-P', M, M, M, WORK, 1, ldwork, il, WORK, 1, itaup, WORK, 1, iwork );
		irwork = ie + M;

		// Compute SVD of bidiagonal of L
		info = zbdsqr( 'upper', M, M, 0, nrhs, S, strideS, offsetS, RWORK, strideRWork, offsetRWork + ie, WORK, 1, ldwork, il, DUM, 1, 1, 0, B, strideB1, strideB2, offsetB, RWORK, strideRWork, offsetRWork + irwork );
		if ( info !== 0 ) {
			rank[ 0 ] = 0;
			return info;
		}

		// Threshold for rank determination
		thr = maxnum( rcond * S[ offsetS ], sfmin );
		if ( rcond < 0.0 ) {
			thr = maxnum( eps * S[ offsetS ], sfmin );
		}
		rank[ 0 ] = 0;
		for ( i = 0; i < M; i++ ) {
			if ( S[ offsetS + (i * strideS) ] > thr ) {
				zdrscl( nrhs, S[ offsetS + (i * strideS) ], B, strideB2, offsetB + (i * strideB1) );
				rank[ 0 ] += 1;
			} else {
				zlaset( 'all', 1, nrhs, CZERO, CZERO, B, strideB1, strideB2, offsetB + (i * strideB1) );
			}
		}
		iwork = il + (M * ldwork);

		// Multiply by right singular vectors of L: X_L = V_L^H^T * (Sigma^+ * ...)
		if ( lwork >= iwork + (maxmn * nrhs) && nrhs > 1 ) { // reference: LWORK >= LDB*NRHS+IWORK-1
			zgemm( 'conjugate-transpose', 'no-transpose', M, nrhs, M, CONE, WORK, 1, ldwork, il, B, strideB1, strideB2, offsetB, CZERO, WORK, 1, M, iwork );
			zlacpy( 'all', M, nrhs, WORK, 1, M, iwork, B, strideB1, strideB2, offsetB );
		} else if ( nrhs > 1 ) {
			chunk = Math.max( 1, Math.floor( ( lwork - iwork ) / M ) );
			for ( i = 0; i < nrhs; i += chunk ) {
				bl = Math.min( nrhs - i, chunk );
				zgemm( 'conjugate-transpose', 'no-transpose', M, bl, M, CONE, WORK, 1, ldwork, il, B, strideB1, strideB2, offsetB + (i * strideB2), CZERO, WORK, 1, M, iwork );
				zlacpy( 'all', M, bl, WORK, 1, M, iwork, B, strideB1, strideB2, offsetB + (i * strideB2) );
			}
		} else if ( nrhs === 1 ) {
			zgemv( 'conjugate-transpose', M, M, CONE, WORK, 1, ldwork, il, B, strideB1, offsetB, CZERO, WORK, 1, iwork );
			zcopy( M, WORK, 1, iwork, B, strideB1, offsetB );
		}

		// Zero out B(M+1:N, 1:NRHS)
		zlaset( 'all', N - M, nrhs, CZERO, CZERO, B, strideB1, strideB2, offsetB + (M * strideB1) );

		// Multiply by Q^H from LQ factorization: X = Q^H * [X_L; 0]
		iwork = itau + M;
		zunmlq( 'left', 'conjugate-transpose', N, nrhs, M, A, strideA1, strideA2, offsetA, WORK, 1, itau, B, strideB1, strideB2, offsetB, WORK, 1, iwork );
	} else {
		// ==========================================
		// Path 2b: N > M, not enough workspace for LQ+copy — direct bidiag
		// ==========================================

		// Real workspace for bidiagonal off-diagonal
		ie = 0;

		// Complex workspace for TAUQ, TAUP
		itauq = 0;
		itaup = itauq + M;
		iwork = itaup + M;

		// Bidiagonal reduction of A (M-by-N)
		zgebrd( M, N, A, strideA1, strideA2, offsetA, S, strideS, offsetS, RWORK, strideRWork, offsetRWork + ie, WORK, 1, itauq, WORK, 1, itaup, WORK, 1, iwork );

		// Multiply B by conjugate-transpose of left bidiagonal transformation
		zunmbr( 'apply-Q', 'left', 'conjugate-transpose', M, nrhs, N, A, strideA1, strideA2, offsetA, WORK, 1, itauq, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

		// Generate right bidiagonal transformation
		zungbr( 'apply-P', M, N, M, A, strideA1, strideA2, offsetA, WORK, 1, itaup, WORK, 1, iwork );
		irwork = ie + M;

		// Compute SVD of bidiagonal (lower bidiagonal for M < N)
		info = zbdsqr( 'lower', M, N, 0, nrhs, S, strideS, offsetS, RWORK, strideRWork, offsetRWork + ie, A, strideA1, strideA2, offsetA, DUM, 1, 1, 0, B, strideB1, strideB2, offsetB, RWORK, strideRWork, offsetRWork + irwork );
		if ( info !== 0 ) {
			rank[ 0 ] = 0;
			return info;
		}

		// Threshold for rank determination
		thr = maxnum( rcond * S[ offsetS ], sfmin );
		if ( rcond < 0.0 ) {
			thr = maxnum( eps * S[ offsetS ], sfmin );
		}
		rank[ 0 ] = 0;
		for ( i = 0; i < M; i++ ) {
			if ( S[ offsetS + (i * strideS) ] > thr ) {
				zdrscl( nrhs, S[ offsetS + (i * strideS) ], B, strideB2, offsetB + (i * strideB1) );
				rank[ 0 ] += 1;
			} else {
				zlaset( 'all', 1, nrhs, CZERO, CZERO, B, strideB1, strideB2, offsetB + (i * strideB1) );
			}
		}

		// Multiply by right singular vectors: X = V^H^T * (Sigma^+ * ...)
		if ( lwork >= maxmn * nrhs && nrhs > 1 ) { // reference: LWORK >= LDB*NRHS, with LDB = max(M,N) the row extent of B (never a stride)
			zgemm( 'conjugate-transpose', 'no-transpose', N, nrhs, M, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, CZERO, WORK, 1, N, 0 );
			zlacpy( 'all', N, nrhs, WORK, 1, N, 0, B, strideB1, strideB2, offsetB );
		} else if ( nrhs > 1 ) {
			chunk = Math.max( 1, Math.floor( lwork / N ) );
			for ( i = 0; i < nrhs; i += chunk ) {
				bl = Math.min( nrhs - i, chunk );
				zgemm( 'conjugate-transpose', 'no-transpose', N, bl, M, CONE, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + (i * strideB2), CZERO, WORK, 1, N, 0 );
				zlacpy( 'all', N, bl, WORK, 1, N, 0, B, strideB1, strideB2, offsetB + (i * strideB2) );
			}
		} else if ( nrhs === 1 ) {
			zgemv( 'conjugate-transpose', M, N, CONE, A, strideA1, strideA2, offsetA, B, strideB1, offsetB, CZERO, WORK, 1, 0 );
			zcopy( N, WORK, 1, 0, B, strideB1, offsetB );
		}
	}

	// Undo scaling
	if ( iascl === 1 ) {
		zlascl( 'general', 0, 0, anrm, smlnum, N, nrhs, B, strideB1, strideB2, offsetB );
		dlascl( 'general', 0, 0, smlnum, anrm, minmn, 1, S, strideS, strideS, offsetS );
	} else if ( iascl === 2 ) {
		zlascl( 'general', 0, 0, anrm, bignum, N, nrhs, B, strideB1, strideB2, offsetB );
		dlascl( 'general', 0, 0, bignum, anrm, minmn, 1, S, strideS, strideS, offsetS );
	}
	if ( ibscl === 1 ) {
		zlascl( 'general', 0, 0, smlnum, bnrm, N, nrhs, B, strideB1, strideB2, offsetB );
	} else if ( ibscl === 2 ) {
		zlascl( 'general', 0, 0, bignum, bnrm, N, nrhs, B, strideB1, strideB2, offsetB );
	}

	return 0;
}

/**
* Computes the minimum complex WORK length (from `offsetWork`) that `zgelss` needs: the reference's `MINWRK`.
*
* `MINWRK = 2*N + MAX( NRHS, M )` for `M >= N` and `2*M + MAX( NRHS, N )` for `M < N`. The blocked callees shrink their block size to the workspace they are given, so every path the workspace selects fits in it.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @returns {integer} workspace size (in complex elements)
*/
function computeMinWorkSize( M, N, nrhs ) {
	if ( Math.min( M, N ) === 0 ) {
		return 1;
	}
	if ( M >= N ) {
		return ( 2 * N ) + Math.max( nrhs, M );
	}
	return ( 2 * M ) + Math.max( nrhs, N );
}

/**
* Returns the ZUNMBR workspace query for applying Q from the left to the NRHS columns of B (`ZUNMBR( 'Q', 'L', 'C', M, NRHS, K, ... )`, LWORK = -1).
*
* @private
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @returns {PositiveInteger} optimal workspace size
*/
function lworkZunmbr( M, nrhs ) {
	if ( M > 0 && nrhs > 0 ) {
		// The reference's OPTS is SIDE // TRANS:
		return nrhs * ilaenv( 1, 'ZUNMQR', 'LC', M - 1, nrhs, M - 1, -1 );
	}
	return 1;
}

/**
* Returns the ZUNGBR workspace query for generating P**H (`ZUNGBR( 'P', M, N, K, ... )`, LWORK = -1, which queries ZUNGLQ).
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} K - number of reflectors
* @returns {PositiveInteger} optimal workspace size
*/
function lworkZungbrP( M, N, K ) {
	let lwkopt = 1;
	if ( K < N ) {
		lwkopt = Math.max( 1, M ) * ilaenv( 1, 'ZUNGLQ', ' ', M, N, K, -1 );
	} else if ( N > 1 ) {
		lwkopt = Math.max( 1, N - 1 ) * ilaenv( 1, 'ZUNGLQ', ' ', N - 1, N - 1, N - 1, -1 );
	}
	return Math.max( lwkopt, Math.min( M, N ) );
}

/**
* Returns the ZGEBRD workspace query for an M-by-N matrix (LWORK = -1).
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @returns {PositiveInteger} optimal workspace size
*/
function lworkZgebrd( M, N ) {
	return ( M + N ) * Math.max( 1, ilaenv( 1, 'ZGEBRD', ' ', M, N, -1, -1 ) );
}

/**
* Returns the optimal complex WORK length for `zgelss`: the reference's `MAXWRK`.
*
* Each term is the reference's: its own ILAENV queries on the QR-first path, and the callees' workspace queries (`LWORK = -1`) elsewhere, with the block size from `ilaenv` as each callee queries it.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @returns {PositiveInteger} workspace size (in complex elements)
*/
function computeWorkSize( M, N, nrhs ) {
	let maxwrk, minwrk, mm;

	const minmn = Math.min( M, N );
	if ( minmn === 0 ) {
		return 1;
	}
	maxwrk = 1;
	mm = M;
	const mnthr = ilaenv( 6, 'ZGELSS', ' ', M, N, nrhs, -1 );
	if ( M >= N && M >= mnthr ) {
		// Path 1a: the reference's own block-size queries for ZGEQRF and ZUNMQR( 'L', 'C', M, NRHS, N ):
		mm = N;
		maxwrk = Math.max( maxwrk, N + ( N * ilaenv( 1, 'ZGEQRF', ' ', M, N, -1, -1 ) ) );
		maxwrk = Math.max( maxwrk, N + ( nrhs * ilaenv( 1, 'ZUNMQR', 'LC', M, nrhs, N, -1 ) ) );
	}
	if ( M >= N ) {
		// Path 1: ZGEBRD( MM, N ), ZUNMBR( 'Q', 'L', 'C', MM, NRHS, N ), ZUNGBR( 'P', N, N, N ):
		maxwrk = Math.max( maxwrk, ( 2 * N ) + lworkZgebrd( mm, N ) );
		maxwrk = Math.max( maxwrk, ( 2 * N ) + lworkZunmbr( mm, nrhs ) );
		maxwrk = Math.max( maxwrk, ( 2 * N ) + lworkZungbrP( N, N, N ) );
		maxwrk = Math.max( maxwrk, N * nrhs );
		minwrk = ( 2 * N ) + Math.max( nrhs, M );
		return Math.max( minwrk, maxwrk );
	}
	minwrk = ( 2 * M ) + Math.max( nrhs, N );
	if ( N >= mnthr ) {
		// Path 2a: ZGELQF( M, N ), ZGEBRD( M, M ), ZUNMBR( 'Q', 'L', 'C', M, NRHS, N ), ZUNGBR( 'P', M, M, M ), ZUNMLQ( 'L', 'C', N, NRHS, M ):
		maxwrk = M + ( M * ilaenv( 1, 'ZGELQF', ' ', M, N, -1, -1 ) );
		maxwrk = Math.max( maxwrk, ( 3 * M ) + ( M * M ) + lworkZgebrd( M, M ) );
		maxwrk = Math.max( maxwrk, ( 3 * M ) + ( M * M ) + lworkZunmbr( M, nrhs ) );
		maxwrk = Math.max( maxwrk, ( 3 * M ) + ( M * M ) + lworkZungbrP( M, M, M ) );
		if ( nrhs > 1 ) {
			maxwrk = Math.max( maxwrk, ( M * M ) + M + ( M * nrhs ) );
		} else {
			maxwrk = Math.max( maxwrk, ( M * M ) + ( 2 * M ) );
		}
		maxwrk = Math.max( maxwrk, M + ( Math.max( 1, nrhs ) * Math.min( NBMAX, ilaenv( 1, 'ZUNMLQ', 'LC', N, nrhs, M, -1 ) ) ) + TSIZE );
	} else {
		// Path 2: ZGEBRD( M, N ), ZUNMBR( 'Q', 'L', 'C', M, NRHS, M ), ZUNGBR( 'P', M, N, M ):
		maxwrk = ( 2 * M ) + lworkZgebrd( M, N );
		maxwrk = Math.max( maxwrk, ( 2 * M ) + lworkZunmbr( M, nrhs ) );
		maxwrk = Math.max( maxwrk, ( 2 * M ) + lworkZungbrP( M, N, M ) );
		maxwrk = Math.max( maxwrk, N * nrhs );
	}
	return Math.max( minwrk, maxwrk );
}


// EXPORTS //

export default zgelss;
export { computeMinWorkSize, computeWorkSize };
