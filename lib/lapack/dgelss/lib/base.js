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

import { maxnum } from '../../../util.js';
import dgeqrf from '../../dgeqrf/lib/base.js';
import dormqr from '../../dormqr/lib/base.js';
import dgelqf from '../../dgelqf/lib/base.js';
import dormlq from '../../dormlq/lib/base.js';
import dgebrd from '../../dgebrd/lib/base.js';
import dormbr from '../../dormbr/lib/base.js';
import dorgbr from '../../dorgbr/lib/base.js';
import dbdsqr from '../../dbdsqr/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlascl from '../../dlascl/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dlange from '../../dlange/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dgemm from '../../../blas/dgemm/lib/base.js';
import dgemv from '../../../blas/dgemv/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import drscl from '../../drscl/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

// The reference DORMQR/DORMLQ's PARAMETERs NBMAX = 64 and LDT = NBMAX + 1, whose T block TSIZE = LDT*NBMAX enters their workspace queries:
const NBMAX = 64;
const TSIZE = ( NBMAX + 1 ) * NBMAX;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const DUM_DGELSS = new Float64Array( 1 );


// FUNCTIONS //

/**
* Returns the crossover point MNTHR: the reference's `ILAENV( 6, 'DGELSS', ' ', M, N, NRHS, -1 )`.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @returns {NonNegativeInteger} crossover point
*/
function crossover( M, N, nrhs ) {
	return ilaenv( 6, 'DGELSS', ' ', M, N, nrhs, -1 );
}

/**
* Returns the minimum WORK length (from `offsetWork`) that `dgelss` needs: the reference's `MINWRK`.
*
* For `M >= N` this is `MAX( 3*N + MM, 3*N + NRHS, 5*N )`, with `MM = N` on the QR-first path (`M >= MNTHR`) and `MM = M` otherwise; for `M < N` it is `MAX( 3*M + NRHS, 3*M + N, 5*M )`. The blocked callees shrink their block size to the workspace they are given, so every path the workspace selects fits in it.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @returns {NonNegativeInteger} minimum workspace length
*/
function computeMinWorkSize( M, N, nrhs ) {
	const minmn = Math.min( M, N );
	if ( minmn === 0 ) {
		return 0;
	}
	const mnthr = crossover( M, N, nrhs );
	if ( M >= N ) {
		const mm = ( M >= mnthr ) ? N : M;
		return Math.max( ( 3 * N ) + mm, ( 3 * N ) + nrhs, 5 * N );
	}
	return Math.max( ( 3 * M ) + nrhs, ( 3 * M ) + N, 5 * M );
}

/**
* Returns the optimal WORK length for `dgelss`: the reference's `MAXWRK`.
*
* Each term is the callee's own workspace query (`LWORK = -1`) at the reference's arguments, with the block size from `ilaenv` as the callee queries it: DGEQRF `N*NB`, DGELQF `M*NB`, DGEBRD `(M+N)*NB`, DORMQR and DORMLQ `NW*NB + TSIZE`, DORMBR `NW*NB` (`NW = max(1,NRHS)`), and DORGBR its DORGLQ query (at least `min(M,N)`).
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {NonNegativeInteger} nrhs - number of right hand sides
* @returns {PositiveInteger} optimal workspace length
*/
function computeWorkSize( M, N, nrhs ) {
	let lworkDorgbr, lworkDormbr, lworkDgebrd, maxwrk, minwrk, bdspac, mm;

	const minmn = Math.min( M, N );
	const nw = Math.max( 1, nrhs ); // NW of DORMQR/DORMLQ/DORMBR, applied from the left to the NRHS columns of B
	if ( minmn === 0 ) {
		return 1;
	}
	maxwrk = 1;
	mm = M;
	const mnthr = crossover( M, N, nrhs );
	if ( M >= N && M >= mnthr ) {
		// Path 1a: DGEQRF( M, N ), DORMQR( 'L', 'T', M, NRHS, N ); the callees' OPTS is SIDE // TRANS:
		mm = N;
		maxwrk = Math.max( maxwrk, N + ( N * ilaenv( 1, 'DGEQRF', ' ', M, N, -1, -1 ) ) );
		maxwrk = Math.max( maxwrk, N + ( nw * Math.min( NBMAX, ilaenv( 1, 'DORMQR', 'LT', M, nrhs, N, -1 ) ) ) + TSIZE );
	}
	if ( M >= N ) {
		// Path 1: DGEBRD( MM, N ), DORMBR( 'Q', 'L', 'T', MM, NRHS, N ), DORGBR( 'P', N, N, N ):
		bdspac = Math.max( 1, 5 * N );
		lworkDgebrd = ( mm + N ) * Math.max( 1, ilaenv( 1, 'DGEBRD', ' ', mm, N, -1, -1 ) );
		lworkDormbr = nw * ilaenv( 1, 'DORMQR', 'LT', mm - 1, nrhs, mm - 1, -1 );
		lworkDorgbr = ( N > 1 ) ? Math.max( 1, N - 1 ) * ilaenv( 1, 'DORGLQ', ' ', N - 1, N - 1, N - 1, -1 ) : 1;
		lworkDorgbr = Math.max( lworkDorgbr, N );
		maxwrk = Math.max( maxwrk, ( 3 * N ) + lworkDgebrd );
		maxwrk = Math.max( maxwrk, ( 3 * N ) + lworkDormbr );
		maxwrk = Math.max( maxwrk, ( 3 * N ) + lworkDorgbr );
		maxwrk = Math.max( maxwrk, bdspac );
		maxwrk = Math.max( maxwrk, N * nrhs );
		minwrk = Math.max( ( 3 * N ) + mm, ( 3 * N ) + nrhs, bdspac );
		return Math.max( minwrk, maxwrk );
	}
	bdspac = Math.max( 1, 5 * M );
	minwrk = Math.max( ( 3 * M ) + nrhs, ( 3 * M ) + N, bdspac );
	lworkDormbr = nw * ilaenv( 1, 'DORMQR', 'LT', M - 1, nrhs, M - 1, -1 );
	if ( N >= mnthr ) {
		// Path 2a: DGELQF( M, N ), DGEBRD( M, M ), DORMBR( 'Q', 'L', 'T', M, NRHS, N ), DORGBR( 'P', M, M, M ), DORMLQ( 'L', 'T', N, NRHS, M ):
		lworkDgebrd = 2 * M * Math.max( 1, ilaenv( 1, 'DGEBRD', ' ', M, M, -1, -1 ) );
		lworkDorgbr = ( M > 1 ) ? Math.max( 1, M - 1 ) * ilaenv( 1, 'DORGLQ', ' ', M - 1, M - 1, M - 1, -1 ) : 1;
		lworkDorgbr = Math.max( lworkDorgbr, M );
		maxwrk = M + ( M * ilaenv( 1, 'DGELQF', ' ', M, N, -1, -1 ) );
		maxwrk = Math.max( maxwrk, ( M * M ) + ( 4 * M ) + lworkDgebrd );
		maxwrk = Math.max( maxwrk, ( M * M ) + ( 4 * M ) + lworkDormbr );
		maxwrk = Math.max( maxwrk, ( M * M ) + ( 4 * M ) + lworkDorgbr );
		maxwrk = Math.max( maxwrk, ( M * M ) + M + bdspac );
		if ( nrhs > 1 ) {
			maxwrk = Math.max( maxwrk, ( M * M ) + M + ( M * nrhs ) );
		} else {
			maxwrk = Math.max( maxwrk, ( M * M ) + ( 2 * M ) );
		}
		maxwrk = Math.max( maxwrk, M + ( nw * Math.min( NBMAX, ilaenv( 1, 'DORMLQ', 'LT', N, nrhs, M, -1 ) ) ) + TSIZE );
	} else {
		// Path 2: DGEBRD( M, N ), DORMBR( 'Q', 'L', 'T', M, NRHS, M ), DORGBR( 'P', M, N, M ):
		lworkDgebrd = ( M + N ) * Math.max( 1, ilaenv( 1, 'DGEBRD', ' ', M, N, -1, -1 ) );
		lworkDorgbr = Math.max( Math.max( 1, M ) * ilaenv( 1, 'DORGLQ', ' ', M, N, M, -1 ), M );
		maxwrk = ( 3 * M ) + lworkDgebrd;
		maxwrk = Math.max( maxwrk, ( 3 * M ) + lworkDormbr );
		maxwrk = Math.max( maxwrk, ( 3 * M ) + lworkDorgbr );
		maxwrk = Math.max( maxwrk, bdspac );
		maxwrk = Math.max( maxwrk, N * nrhs );
	}
	return Math.max( minwrk, maxwrk );
}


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
* @param {Float64Array} A - M-by-N matrix, overwritten on exit
* @param {integer} strideA1 - stride of the first dimension of A
* @param {integer} strideA2 - stride of the second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - on entry, M-by-NRHS (or max(M,N)-by-NRHS) RHS matrix;
* on exit, N-by-NRHS solution matrix (rows max(M,N)+1..N zeroed if M < N)
* @param {integer} strideB1 - stride of the first dimension of B
* @param {integer} strideB2 - stride of the second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} S - output array of singular values in decreasing order (length min(M,N))
* @param {integer} strideS - stride length for S
* @param {NonNegativeInteger} offsetS - starting index for S
* @param {number} rcond - used to determine the effective rank of A.
* Singular values S(i) <= RCOND*S(1) are treated as zero.
* If RCOND < 0, machine precision is used instead.
* @param {Int32Array} rank - output array; rank[0] set to the effective rank of A
* @param {Float64Array} WORK - caller-provided workspace. Must be at least
* `lwork` elements long when accessed with the provided stride/offset.
* Minimum size: `computeMinWorkSize( M, N, nrhs )`, the reference's MINWRK (at most
* `MAX( 1, 3*min(M,N) + MAX( 2*min(M,N), MAX(M,N), NRHS ), 5*min(M,N) )`).
* Larger values enable faster code paths: `computeWorkSize( M, N, nrhs )` (the
* reference's MAXWRK) lets the blocked callees use their ILAENV block size, and
* for N >> M the LQ-first path needs
* `(4*M) + (M*M) + max(M, 2*M-4, NRHS, N-3*M)`.
* @param {integer} strideWork - stride length for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} info - 0 if successful, >0 if DBDSQR did not converge
*/
function dgelss( M, N, nrhs, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, S, strideS, offsetS, rcond, rank, WORK, strideWork, offsetWork ) {
	let ldwork, iascl, ibscl, itauq, itaup, iwork, chunk, info, itau, thr, mm;
	let ie, il, bl, i;

	// Rebase the caller's workspace so the reference's 1-based pointers (ITAU, IE, IWORK, ... starting at WORK(1)) can be used as 0-based indices; a view, not an allocation.
	WORK = WORK.subarray( offsetWork );
	offsetWork = 0;

	const minmn = Math.min( M, N );
	const maxmn = Math.max( M, N );
	const mnthr = crossover( M, N, nrhs );

	// Quick return if dimensions are zero
	if ( M === 0 || N === 0 ) {
		rank[ 0 ] = 0;
		return 0;
	}

	// Caller owns WORK; the effective workspace length is the number of elements
	// available from `offsetWork`. It drives the internal `lwork - iwork`
	// arguments and the block-vs-unblocked path selection (all paths compute the
	// same result; larger workspaces merely enable faster ones).
	const lwork = WORK.length - offsetWork;

	// Get machine parameters
	const eps = dlamch( 'precision' );
	const sfmin = dlamch( 'safe-minimum' );
	const smlnum = sfmin / eps;
	const bignum = 1.0 / smlnum;

	// DUM is a dummy array for dbdsqr (unused VT/U matrix when ncvt=0 or nru=0)
	const DUM = DUM_DGELSS;
	DUM[ 0 ] = 0.0;

	// Scale A if max element is outside [smlnum, bignum]
	const anrm = dlange( 'max', M, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork );
	iascl = 0;
	if ( anrm > 0.0 && anrm < smlnum ) {
		// Scale matrix norm up to smlnum
		dlascl( 'general', 0, 0, anrm, smlnum, M, N, A, strideA1, strideA2, offsetA );
		iascl = 1;
	} else if ( anrm > bignum ) {
		// Scale matrix norm down to bignum
		dlascl( 'general', 0, 0, anrm, bignum, M, N, A, strideA1, strideA2, offsetA );
		iascl = 2;
	} else if ( anrm === 0.0 ) {
		// Matrix all zero. Return zero solution.
		dlaset( 'all', maxmn, nrhs, 0.0, 0.0, B, strideB1, strideB2, offsetB );
		dlaset( 'all', minmn, 1, 0.0, 0.0, S, strideS, strideS, offsetS );
		rank[ 0 ] = 0;
		return 0;
	}

	// Scale B
	const bnrm = dlange( 'max', M, nrhs, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork );
	ibscl = 0;
	if ( bnrm > 0.0 && bnrm < smlnum ) {
		// Scale matrix norm up to smlnum
		dlascl( 'general', 0, 0, bnrm, smlnum, M, nrhs, B, strideB1, strideB2, offsetB );
		ibscl = 1;
	} else if ( bnrm > bignum ) {
		// Scale matrix norm down to bignum
		dlascl( 'general', 0, 0, bnrm, bignum, M, nrhs, B, strideB1, strideB2, offsetB );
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
			itau = 0;       // TAU starts at WORK[0], length N
			iwork = itau + N;

			// Compute A = Q * R
			dgeqrf( M, N, A, strideA1, strideA2, offsetA, WORK, 1, itau, WORK, 1, iwork );

			// Multiply B := Q^T * B
			dormqr('left', 'transpose', M, nrhs, N, A, strideA1, strideA2, offsetA, WORK, 1, itau, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

			// Zero out below-diagonal of R
			if ( N > 1 ) {
				dlaset( 'lower', N - 1, N - 1, 0.0, 0.0, A, strideA1, strideA2, offsetA + strideA1 );
			}
		}

		ie = 0;          // E starts at WORK[0], length N
		itauq = ie + N;  // TAUQ starts at WORK[ie+N], length N
		itaup = itauq + N; // TAUP starts at WORK[itauq+N], length N
		iwork = itaup + N; // scratch space after TAUP

		// Bidiagonal reduction: A = Q_b * B_bd * P_b^T (of the mm-by-N matrix)
		dgebrd( mm, N, A, strideA1, strideA2, offsetA, S, strideS, offsetS, WORK, 1, ie, WORK, 1, itauq, WORK, 1, itaup, WORK, 1, iwork );

		// Multiply B by transpose of left bidiagonal transformation: B := Q_b^T * B
		dormbr('apply-Q', 'left', 'transpose', mm, nrhs, N, A, strideA1, strideA2, offsetA, WORK, 1, itauq, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

		// Generate right bidiagonal transformation: P_b^T stored in A
		dorgbr('apply-P', N, N, N, A, strideA1, strideA2, offsetA, WORK, 1, itaup, WORK, 1, iwork );
		iwork = ie + N;

		// Compute SVD of bidiagonal: S = singular values, A = P_b^T (right singular vectors)

		// B is multiplied by Q_b^T on the left
		info = dbdsqr( 'upper', N, N, 0, nrhs, S, strideS, offsetS, WORK, 1, ie, A, strideA1, strideA2, offsetA, DUM, 1, 1, 0, B, strideB1, strideB2, offsetB, WORK, 1, iwork );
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
				drscl( nrhs, S[ offsetS + (i * strideS) ], B, strideB2, offsetB + (i * strideB1) );
				rank[ 0 ] += 1;
			} else {
				// Zero out the corresponding row of B
				dlaset( 'all', 1, nrhs, 0.0, 0.0, B, strideB1, strideB2, offsetB + (i * strideB1) );
			}
		}

		// Multiply by right singular vectors: X = V^T * (Sigma^+ * Q_b^T * B)
		// A now contains V^T (the right singular vectors), so X = A^T * B
		if ( lwork >= maxmn * nrhs && nrhs > 1 ) { // reference: LWORK >= LDB*NRHS, with LDB = max(M,N) the row extent of B (never a stride)
			dgemm( 'transpose', 'no-transpose', N, nrhs, N, 1.0, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, 0.0, WORK, 1, N, 0 );
			dlacpy( 'all', N, nrhs, WORK, 1, N, 0, B, strideB1, strideB2, offsetB );
		} else if ( nrhs > 1 ) {
			chunk = Math.max( 1, Math.floor( lwork / N ) );
			for ( i = 0; i < nrhs; i += chunk ) {
				bl = Math.min( nrhs - i, chunk );
				dgemm( 'transpose', 'no-transpose', N, bl, N, 1.0, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + (i * strideB2), 0.0, WORK, 1, N, 0 );
				dlacpy( 'all', N, bl, WORK, 1, N, 0, B, strideB1, strideB2, offsetB + (i * strideB2) );
			}
		} else if ( nrhs === 1 ) {
			dgemv( 'transpose', N, N, 1.0, A, strideA1, strideA2, offsetA, B, strideB1, offsetB, 0.0, WORK, 1, 0 );
			dcopy( N, WORK, 1, 0, B, strideB1, offsetB );
		}
	} else if ( N >= mnthr && lwork >= (4 * M) + (M * M) + Math.max( M, (2 * M) - 4, nrhs, N - (3 * M) ) ) {
		// ==========================================
		// Path 2a: N >> M — LQ factorization with workspace copy
		// ==========================================
		ldwork = M;

		// Check if we can use a larger ldwork for better performance
		if ( lwork >= Math.max( (4 * M) + (M * M) + Math.max( M, (2 * M) - 4, nrhs, N - (3 * M) ), (M * M) + M + (M * nrhs) ) ) {
			ldwork = Math.max( M, Math.floor( Math.sqrt( lwork - (3 * M) ) ) );

			// Cap ldwork to a reasonable value
			if ( ldwork > M ) {
				ldwork = M; // keep simple — no LDA optimization needed in JS
			}
		}

		itau = 0;        // TAU starts at WORK[0], length M
		iwork = M;       // scratch after TAU

		// Compute A = L * Q
		dgelqf(M, N, A, strideA1, strideA2, offsetA, WORK, 1, itau, WORK, 1, iwork );

		il = iwork; // IL: copy of L starts here, ldwork-by-M stored column-major

		// Copy L into workspace and zero it in A
		dlacpy( 'lower', M, M, A, strideA1, strideA2, offsetA, WORK, 1, ldwork, il );
		dlaset( 'upper', M - 1, M - 1, 0.0, 0.0, WORK, 1, ldwork, il + ldwork );

		ie = il + (ldwork * M);
		itauq = ie + M;
		itaup = itauq + M;
		iwork = itaup + M;

		// Bidiagonal reduction of L (M-by-M)
		dgebrd( M, M, WORK, 1, ldwork, il, S, strideS, offsetS, WORK, 1, ie, WORK, 1, itauq, WORK, 1, itaup, WORK, 1, iwork );

		// Multiply B by transpose of left bidiagonal transformation: B := Q_b^T * B
		dormbr('apply-Q', 'left', 'transpose', M, nrhs, M, WORK, 1, ldwork, il, WORK, 1, itauq, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

		// Generate right bidiagonal transformation of L
		dorgbr('apply-P', M, M, M, WORK, 1, ldwork, il, WORK, 1, itaup, WORK, 1, iwork );
		iwork = ie + M;

		// Compute SVD of bidiagonal of L
		info = dbdsqr( 'upper', M, M, 0, nrhs, S, strideS, offsetS, WORK, 1, ie, WORK, 1, ldwork, il, DUM, 1, 1, 0, B, strideB1, strideB2, offsetB, WORK, 1, iwork );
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
				drscl( nrhs, S[ offsetS + (i * strideS) ], B, strideB2, offsetB + (i * strideB1) );
				rank[ 0 ] += 1;
			} else {
				dlaset( 'all', 1, nrhs, 0.0, 0.0, B, strideB1, strideB2, offsetB + (i * strideB1) );
			}
		}
		iwork = ie;

		// Multiply by right singular vectors of L: X_L = V_L^T * (Sigma^+ * ...)
		if ( lwork >= iwork + (maxmn * nrhs) && nrhs > 1 ) { // reference: LWORK >= LDB*NRHS+IWORK-1, LDB = max(M,N)
			dgemm( 'transpose', 'no-transpose', M, nrhs, M, 1.0, WORK, 1, ldwork, il, B, strideB1, strideB2, offsetB, 0.0, WORK, 1, M, iwork );
			dlacpy( 'all', M, nrhs, WORK, 1, M, iwork, B, strideB1, strideB2, offsetB );
		} else if ( nrhs > 1 ) {
			chunk = Math.max( 1, Math.floor( ( lwork - iwork ) / M ) );
			for ( i = 0; i < nrhs; i += chunk ) {
				bl = Math.min( nrhs - i, chunk );
				dgemm( 'transpose', 'no-transpose', M, bl, M, 1.0, WORK, 1, ldwork, il, B, strideB1, strideB2, offsetB + (i * strideB2), 0.0, WORK, 1, M, iwork );
				dlacpy( 'all', M, bl, WORK, 1, M, iwork, B, strideB1, strideB2, offsetB + (i * strideB2) );
			}
		} else if ( nrhs === 1 ) {
			dgemv( 'transpose', M, M, 1.0, WORK, 1, ldwork, il, B, strideB1, offsetB, 0.0, WORK, 1, iwork );
			dcopy( M, WORK, 1, iwork, B, strideB1, offsetB );
		}

		// Zero out B(M+1:N, 1:NRHS)
		dlaset( 'all', N - M, nrhs, 0.0, 0.0, B, strideB1, strideB2, offsetB + (M * strideB1) );

		// Multiply by Q^T from LQ factorization: X = Q^T * [X_L; 0]
		iwork = itau + M;
		dormlq('left', 'transpose', N, nrhs, M, A, strideA1, strideA2, offsetA, WORK, 1, itau, B, strideB1, strideB2, offsetB, WORK, 1, iwork );
	} else {
		// ==========================================
		// Path 2b: N > M, not enough workspace for LQ+copy — direct bidiag
		// ==========================================
		ie = 0;
		itauq = ie + M;
		itaup = itauq + M;
		iwork = itaup + M;

		// Bidiagonal reduction of A (M-by-N)
		dgebrd( M, N, A, strideA1, strideA2, offsetA, S, strideS, offsetS, WORK, 1, ie, WORK, 1, itauq, WORK, 1, itaup, WORK, 1, iwork );

		// Multiply B by transpose of left bidiagonal transformation
		dormbr('apply-Q', 'left', 'transpose', M, nrhs, N, A, strideA1, strideA2, offsetA, WORK, 1, itauq, B, strideB1, strideB2, offsetB, WORK, 1, iwork );

		// Generate right bidiagonal transformation
		dorgbr('apply-P', M, N, M, A, strideA1, strideA2, offsetA, WORK, 1, itaup, WORK, 1, iwork );
		iwork = ie + M;

		// Compute SVD of bidiagonal (lower bidiagonal for M < N)
		info = dbdsqr( 'lower', M, N, 0, nrhs, S, strideS, offsetS, WORK, 1, ie, A, strideA1, strideA2, offsetA, DUM, 1, 1, 0, B, strideB1, strideB2, offsetB, WORK, 1, iwork );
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
				drscl( nrhs, S[ offsetS + (i * strideS) ], B, strideB2, offsetB + (i * strideB1) );
				rank[ 0 ] += 1;
			} else {
				dlaset( 'all', 1, nrhs, 0.0, 0.0, B, strideB1, strideB2, offsetB + (i * strideB1) );
			}
		}

		// Multiply by right singular vectors: X = V^T * (Sigma^+ * ...)
		if ( lwork >= maxmn * nrhs && nrhs > 1 ) { // reference: LWORK >= LDB*NRHS, with LDB = max(M,N) the row extent of B (never a stride)
			dgemm( 'transpose', 'no-transpose', N, nrhs, M, 1.0, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, 0.0, WORK, 1, N, 0 );
			dlacpy( 'all', N, nrhs, WORK, 1, N, 0, B, strideB1, strideB2, offsetB );
		} else if ( nrhs > 1 ) {
			chunk = Math.max( 1, Math.floor( lwork / N ) );
			for ( i = 0; i < nrhs; i += chunk ) {
				bl = Math.min( nrhs - i, chunk );
				dgemm( 'transpose', 'no-transpose', N, bl, M, 1.0, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB + (i * strideB2), 0.0, WORK, 1, N, 0 );
				dlacpy( 'all', N, bl, WORK, 1, N, 0, B, strideB1, strideB2, offsetB + (i * strideB2) );
			}
		} else if ( nrhs === 1 ) {
			dgemv( 'transpose', M, N, 1.0, A, strideA1, strideA2, offsetA, B, strideB1, offsetB, 0.0, WORK, 1, 0 );
			dcopy( N, WORK, 1, 0, B, strideB1, offsetB );
		}
	}

	// Undo scaling
	if ( iascl === 1 ) {
		dlascl( 'general', 0, 0, anrm, smlnum, N, nrhs, B, strideB1, strideB2, offsetB );
		dlascl( 'general', 0, 0, smlnum, anrm, minmn, 1, S, strideS, strideS, offsetS );
	} else if ( iascl === 2 ) {
		dlascl( 'general', 0, 0, anrm, bignum, N, nrhs, B, strideB1, strideB2, offsetB );
		dlascl( 'general', 0, 0, bignum, anrm, minmn, 1, S, strideS, strideS, offsetS );
	}
	if ( ibscl === 1 ) {
		dlascl( 'general', 0, 0, smlnum, bnrm, N, nrhs, B, strideB1, strideB2, offsetB );
	} else if ( ibscl === 2 ) {
		dlascl( 'general', 0, 0, bignum, bnrm, N, nrhs, B, strideB1, strideB2, offsetB );
	}

	return 0;
}


// EXPORTS //

export default dgelss;
export { computeMinWorkSize, computeWorkSize };
