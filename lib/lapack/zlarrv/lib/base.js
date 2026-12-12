/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-depth, max-statements, max-lines-per-function, max-lines */

// MODULES //

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret, maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlarrb from '../../dlarrb/lib/base.js';
import dlarrf from '../../dlarrf/lib/base.js';
import zlar1v from '../../zlar1v/lib/base.js';
import zlaset from '../../zlaset/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import zdscal from '../../../blas/zdscal/lib/base.js';


// VARIABLES //

const abs = Math.abs;
const ln = Math.log;
const MAXITR = 10;
const CZERO = new Complex128( 0.0, 0.0 );
const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const THREE = 3.0;
const FOUR = 4.0;
const HALF = 0.5;
const EPS = dlamch( 'precision' );

// Scalar outputs of the callees (S10), reused across calls:
const TAU = new Float64Array( 1 );
const NEGCNT = new Int32Array( 1 );
const ZTZ = new Float64Array( 1 );
const MINGMA = new Float64Array( 1 );
const TWIST = new Int32Array( 1 );
const NRMINV = new Float64Array( 1 );
const RESID = new Float64Array( 1 );
const RQCORR = new Float64Array( 1 );


// MAIN //

/**
* Computes the eigenvectors of the tridiagonal matrix `T = L*D*L^T`, given `L`, `D` and approximations to its eigenvalues, as the columns of a complex matrix.
*
* ## Notes
*
* -   The representation `L*D*L^T` and the eigenvalue approximations are those `dlarre` returns; the eigenvectors are real, stored in a complex `Z` with zero imaginary parts (the back-transformation step of `zstemr`).
* -   Index arrays (`ISPLIT`, `IBLOCK`, `INDEXW`, `ISUPPZ`) are 0-based; so are the scalars `dol` and `dou`.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} vl - lower bound of the interval that contains the desired eigenvalues (`vl < vu`); with `dol = 0` and `dou = M-1` it bounds the left gap of the first cluster
* @param {number} vu - upper bound of the interval that contains the desired eigenvalues (`vl < vu`); not referenced
* @param {Float64Array} d - on entry, the `N` diagonal elements of `D`; on exit, may be overwritten
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} l - on entry, the `N-1` subdiagonal elements of the unit bidiagonal `L` in elements `0` to `N-2`, and the shift of each block's representation in its last row (`l[ISPLIT[k]]`); on exit, may be overwritten
* @param {integer} strideL - stride length for `l`
* @param {NonNegativeInteger} offsetL - starting index for `l`
* @param {number} pivmin - minimum pivot allowed in the Sturm sequence
* @param {Int32Array} ISPLIT - splitting points, 0-based: block `k` ends at row `ISPLIT[k]` (the reference stores 1-based rows)
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} offsetISPLIT - starting index for `ISPLIT`
* @param {NonNegativeInteger} M - total number of input eigenvalues
* @param {integer} dol - index (0-based) of the first eigenvector to compute; `0` for all
* @param {integer} dou - index (0-based) of the last eigenvector to compute; `M-1` for all
* @param {number} minrgp - minimum relative gap of an eigenvalue for it to be treated as a singleton
* @param {number} rtol1 - relative tolerance for bisection, with respect to the gap (overridden by `4*eps` unless `dol = 0` and `dou = M-1`)
* @param {number} rtol2 - relative tolerance for bisection, with respect to the eigenvalue (overridden by `4*eps` unless `dol = 0` and `dou = M-1`)
* @param {Float64Array} w - on entry, the `M` eigenvalue approximations relative to each block's shift; on exit, the refined eigenvalues of `T`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} WERR - semiwidths of the uncertainty intervals of the eigenvalues (in/out)
* @param {integer} strideWERR - stride length for `WERR`
* @param {NonNegativeInteger} offsetWERR - starting index for `WERR`
* @param {Float64Array} WGAP - separations from each eigenvalue to the next larger one (in/out)
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {NonNegativeInteger} offsetWGAP - starting index for `WGAP`
* @param {Int32Array} IBLOCK - 0-based block number of each eigenvalue (the reference stores 1-based)
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {NonNegativeInteger} offsetIBLOCK - starting index for `IBLOCK`
* @param {Int32Array} INDEXW - 0-based index of each eigenvalue within its block (the reference stores 1-based)
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {NonNegativeInteger} offsetINDEXW - starting index for `INDEXW`
* @param {Float64Array} GERS - the `2*N` Gerschgorin interval endpoints (`GERS[2i]`, `GERS[2i+1]` for row `i`)
* @param {integer} strideGERS - stride length for `GERS`
* @param {NonNegativeInteger} offsetGERS - starting index for `GERS`
* @param {Complex128Array} Z - output: the orthonormal eigenvectors, column `i` for eigenvalue `i` (columns `dol` to `dou` when a subset is requested)
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Int32Array} ISUPPZ - output: 0-based support of each eigenvector: column `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]` (the reference stores 1-based rows)
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Float64Array} WORK - workspace of length `12*N`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - workspace of length `7*N`
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code: `0` on success; `> 0` if the inverse iteration did not converge (`5`); `< 0` if the internal bisection (`dlarrb`) failed (`-1`, `-3`) or no new representation was found for a cluster or the representation tree is too deep (`-2`)
*/
function zlarrv( N, vl, vu, d, strideD, offsetD, l, strideL, offsetL, pivmin, ISPLIT, strideISPLIT, offsetISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let MINIWSIZE;
	let MINWSIZE;
	let INDLLD;
	let INDIN1;
	let INDIN2;
	let INDWRK;
	let IINDC1;
	let IINDC2;
	let IINDWK;
	let OLDNCL;
	let OLDIEN;
	let NEWFTT;
	let ZUSEDL;
	let ZUSEDU;
	let ZUSEDW;
	let NEWSIZ;
	let OLDCLS;
	let NEWCLS;
	let OLDFST;
	let OLDLST;
	let NEWFST;
	let NEWLST;
	let WBEGIN;
	let IBEGIN;
	let ISUPMN;
	let ISUPMX;
	let WINDEX;
	let WINDMN;
	let WINDPL;
	let INDEIG;
	let NDEPTH;
	let PARITY;
	let STP2II;
	let TRYRQC;
	let NEEDBS;
	let USEDBS;
	let USEDRQ;
	let SPDIAM;
	let SAVGAP = 0;
	let SSIGMA;
	let BSTRES = 0;
	let GAPTOL;
	let SGNDEF;
	let OFFSET;
	let LAMBDA = 0;
	let RQTOL;
	let IINDR;
	let INDLD;
	let NCLUS;
	let IDONE;
	let ESKIP;
	let FUDGE;
	let SIGMA;
	let IINFO;
	let ITMP1;
	let RIGHT;
	let ZFROM;
	let LEFT;
	let IEND;
	let WEND;
	let JBLK;
	let ITER;
	let LGAP;
	let RGAP;
	let BSTW = 0;
	let ZTO;
	let GAP;
	let TOL;
	let TMP;
	let IN;
	let IM;
	let GL;
	let GU;
	let II;
	let Zv;
	let iz;
	let P;
	let Q;
	let I;
	let J;
	let K;

	// dol and dou are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	dol += 1;
	dou += 1;

	if ( N <= 0 || M <= 0 ) {
		return 0;
	}
	Zv = reinterpret( Z, 0 );

	// The first N entries of WORK are reserved for the eigenvalues
	INDLD = N + 1;
	INDLLD = ( 2 * N ) + 1;
	INDIN1 = ( 3 * N ) + 1;
	INDIN2 = ( 4 * N ) + 1;
	INDWRK = ( 5 * N ) + 1;
	MINWSIZE = 12 * N;
	for ( I = 1; I <= MINWSIZE; I++ ) {
		WORK[ offsetWork + ( ( I - 1 ) * strideWork ) ] = ZERO;
	}

	// IWORK(IINDR+1:IINDR+N) hold the twist indices R for the factorization used to compute the FP vector, 1-based as in the reference (0 = not yet chosen); the calls to ZLAR1V convert
	IINDR = 0;

	// IWORK(IINDC1+1:IINC2+N) are used to store the clusters of the current layer and the one above
	IINDC1 = N;
	IINDC2 = 2 * N;
	IINDWK = ( 3 * N ) + 1;
	MINIWSIZE = 7 * N;
	for ( I = 1; I <= MINIWSIZE; I++ ) {
		IWORK[ offsetIWork + ( ( I - 1 ) * strideIWork ) ] = 0;
	}

	ZUSEDL = 1;
	if ( dol > 1 ) {
		// Set lower bound for use of Z
		ZUSEDL = dol - 1;
	}
	ZUSEDU = M;
	if ( dou < M ) {
		// Set lower bound for use of Z
		ZUSEDU = dou + 1;
	}

	// The width of the part of Z that is used
	ZUSEDW = ZUSEDU - ZUSEDL + 1;
	zlaset( 'all', N, ZUSEDW, CZERO, CZERO, Z, strideZ1, strideZ2, offsetZ + ( ( ZUSEDL - 1 ) * strideZ2 ) );

	RQTOL = TWO * EPS;

	// Set expert flags for standard code.
	TRYRQC = true;
	if ( dol === 1 && dou === M ) {
		// Standard case: no override of rtol1, rtol2
	} else {
		// Only selected eigenpairs are computed. Since the other evalues are not refined by RQ iteration, bisection has to compute to full accuracy.
		rtol1 = FOUR * EPS;
		rtol2 = FOUR * EPS;
	}

	// The entries WBEGIN:WEND in W, WERR, WGAP correspond to the desired eigenvalues. The support of the nonzero eigenvector entries is contained in the interval IBEGIN:IEND. Remark that if k eigenpairs are desired, then the eigenvectors are stored in k contiguous columns of Z.

	// DONE is the number of eigenvectors already computed
	IBEGIN = 1;
	WBEGIN = 1;
	for ( JBLK = 1; JBLK <= IBLOCK[ offsetIBLOCK + ( ( M - 1 ) * strideIBLOCK ) ] + 1; JBLK++ ) {
		IEND = ISPLIT[ offsetISPLIT + ( ( JBLK - 1 ) * strideISPLIT ) ] + 1;
		SIGMA = l[ offsetL + ( ( IEND - 1 ) * strideL ) ];

		// Find the eigenvectors of the submatrix indexed IBEGIN through IEND.
		WEND = WBEGIN - 1;
		while ( WEND < M && IBLOCK[ offsetIBLOCK + ( WEND * strideIBLOCK ) ] + 1 === JBLK ) {
			WEND += 1;
		}
		if ( WEND < WBEGIN ) {
			IBEGIN = IEND + 1;
			continue;
		} else if ( WEND < dol || WBEGIN > dou ) {
			IBEGIN = IEND + 1;
			WBEGIN = WEND + 1;
			continue;
		}

		// Find local spectral diameter of the block
		GL = GERS[ offsetGERS + ( ( ( 2 * IBEGIN ) - 2 ) * strideGERS ) ];
		GU = GERS[ offsetGERS + ( ( ( 2 * IBEGIN ) - 1 ) * strideGERS ) ];
		for ( I = IBEGIN + 1; I <= IEND; I++ ) {
			GL = minnum( GERS[ offsetGERS + ( ( ( 2 * I ) - 2 ) * strideGERS ) ], GL );
			GU = maxnum( GERS[ offsetGERS + ( ( ( 2 * I ) - 1 ) * strideGERS ) ], GU );
		}
		SPDIAM = GU - GL;

		// OLDIEN is the last index of the previous block
		OLDIEN = IBEGIN - 1;

		// Calculate the size of the current block
		IN = IEND - IBEGIN + 1;

		// The number of eigenvalues in the current block
		IM = WEND - WBEGIN + 1;

		// This is for a 1x1 block
		if ( IBEGIN === IEND ) {
			iz = 2 * ( offsetZ + ( ( IBEGIN - 1 ) * strideZ1 ) + ( ( WBEGIN - 1 ) * strideZ2 ) );
			Zv[ iz ] = ONE;
			Zv[ iz + 1 ] = ZERO;
			ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WBEGIN ) - 2 ) * strideISUPPZ ) ] = IBEGIN - 1;
			ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WBEGIN ) - 1 ) * strideISUPPZ ) ] = IBEGIN - 1;
			w[ offsetW + ( ( WBEGIN - 1 ) * strideW ) ] += SIGMA;
			WORK[ offsetWork + ( ( WBEGIN - 1 ) * strideWork ) ] = w[ offsetW + ( ( WBEGIN - 1 ) * strideW ) ];
			IBEGIN = IEND + 1;
			WBEGIN += 1;
			continue;
		}

		// The desired (shifted) eigenvalues are stored in W(WBEGIN:WEND). Note that these can be approximations, in this case, the corresp. entries of WERR give the size of the uncertainty interval. The eigenvalue approximations will be refined when necessary as high relative accuracy is required for the computation of the corresponding eigenvectors.
		dcopy( IM, w, strideW, offsetW + ( ( WBEGIN - 1 ) * strideW ), WORK, strideWork, offsetWork + ( ( WBEGIN - 1 ) * strideWork ) );

		// We store in W the eigenvalue approximations w.r.t. the original matrix T.
		for ( I = 1; I <= IM; I++ ) {
			w[ offsetW + ( ( WBEGIN + I - 2 ) * strideW ) ] += SIGMA;
		}

		// NDEPTH is the current depth of the representation tree
		NDEPTH = 0;

		// PARITY is either 1 or 0
		PARITY = 1;

		// NCLUS is the number of clusters for the next level of the representation tree, we start with NCLUS = 1 for the root
		NCLUS = 1;
		IWORK[ offsetIWork + ( IINDC1 * strideIWork ) ] = 1;
		IWORK[ offsetIWork + ( ( IINDC1 + 1 ) * strideIWork ) ] = IM;

		// IDONE is the number of eigenvectors already computed in the current block
		IDONE = 0;

		// Loop while( IDONE.LT.IM ): generate the representation tree for the current block and compute the eigenvectors
		while ( IDONE < IM ) {
			// This is a crude protection against infinitely deep trees (not reached by any known input)
			if ( NDEPTH > M ) {
				return -2;
			}

			// Breadth first processing of the current level of the representation tree: OLDNCL = number of clusters on current level
			OLDNCL = NCLUS;

			// Reset NCLUS to count the number of child clusters
			NCLUS = 0;

			PARITY = 1 - PARITY;
			if ( PARITY === 0 ) {
				OLDCLS = IINDC1;
				NEWCLS = IINDC2;
			} else {
				OLDCLS = IINDC2;
				NEWCLS = IINDC1;
			}

			// Process the clusters on the current level
			for ( I = 1; I <= OLDNCL; I++ ) {
				J = OLDCLS + ( 2 * I );

				// OLDFST, OLDLST = first, last index of current cluster. Cluster indices start with 1 and are relative to WBEGIN when accessing W, WGAP, WERR, Z
				OLDFST = IWORK[ offsetIWork + ( ( J - 2 ) * strideIWork ) ];
				OLDLST = IWORK[ offsetIWork + ( ( J - 1 ) * strideIWork ) ];
				if ( NDEPTH > 0 ) {
					// Retrieve relatively robust representation (RRR) of cluster that has been computed at the previous level. The RRR is stored in Z and overwritten once the eigenvectors have been computed or when the cluster is refined
					if ( dol === 1 && dou === M ) {
						// Get representation from location of the leftmost evalue of the cluster
						J = WBEGIN + OLDFST - 1;
					} else if ( WBEGIN + OLDFST - 1 < dol ) {
						// Get representation from the left end of Z array
						J = dol - 1;
					} else if ( WBEGIN + OLDFST - 1 > dou ) {
						// Get representation from the right end of Z array. Unreachable: a child cluster is stored for the next level only when WBEGIN+NEWFST-1 <= dou (otherwise the branch is skipped below), so every cluster retrieved here starts at or before dou
						J = dou;
					} else {
						J = WBEGIN + OLDFST - 1;
					}
					for ( K = 1; K <= IN - 1; K++ ) {
						d[ offsetD + ( ( IBEGIN + K - 2 ) * strideD ) ] = Zv[ 2 * ( offsetZ + ( ( IBEGIN + K - 2 ) * strideZ1 ) + ( ( J - 1 ) * strideZ2 ) ) ];
						l[ offsetL + ( ( IBEGIN + K - 2 ) * strideL ) ] = Zv[ 2 * ( offsetZ + ( ( IBEGIN + K - 2 ) * strideZ1 ) + ( J * strideZ2 ) ) ];
					}
					d[ offsetD + ( ( IEND - 1 ) * strideD ) ] = Zv[ 2 * ( offsetZ + ( ( IEND - 1 ) * strideZ1 ) + ( ( J - 1 ) * strideZ2 ) ) ];
					SIGMA = Zv[ 2 * ( offsetZ + ( ( IEND - 1 ) * strideZ1 ) + ( J * strideZ2 ) ) ];

					// Set the corresponding entries in Z to zero
					zlaset( 'all', IN, 2, CZERO, CZERO, Z, strideZ1, strideZ2, offsetZ + ( ( IBEGIN - 1 ) * strideZ1 ) + ( ( J - 1 ) * strideZ2 ) );
				}

				// Compute DL and DLL of current RRR
				for ( J = IBEGIN; J <= IEND - 1; J++ ) {
					TMP = d[ offsetD + ( ( J - 1 ) * strideD ) ] * l[ offsetL + ( ( J - 1 ) * strideL ) ];
					WORK[ offsetWork + ( ( INDLD + J - 2 ) * strideWork ) ] = TMP;
					WORK[ offsetWork + ( ( INDLLD + J - 2 ) * strideWork ) ] = TMP * l[ offsetL + ( ( J - 1 ) * strideL ) ];
				}

				if ( NDEPTH > 0 ) {
					// P and Q are index of the first and last eigenvalue to compute within the current block
					P = INDEXW[ offsetINDEXW + ( ( WBEGIN + OLDFST - 2 ) * strideINDEXW ) ] + 1;
					Q = INDEXW[ offsetINDEXW + ( ( WBEGIN + OLDLST - 2 ) * strideINDEXW ) ] + 1;

					// Offset for the arrays WORK, WGAP and WERR, i.e., the P-OFFSET through the Q-OFFSET elements of these arrays are to be used.
					OFFSET = INDEXW[ offsetINDEXW + ( ( WBEGIN - 1 ) * strideINDEXW ) ];

					// Perform limited bisection (if necessary) to get approximate eigenvalues to the precision needed.
					IINFO = dlarrb( IN, d, strideD, offsetD + ( ( IBEGIN - 1 ) * strideD ), WORK, strideWork, offsetWork + ( ( INDLLD + IBEGIN - 2 ) * strideWork ), P - 1, Q - 1, rtol1, rtol2, OFFSET, WORK, strideWork, offsetWork + ( ( WBEGIN - 1 ) * strideWork ), WGAP, strideWGAP, offsetWGAP + ( ( WBEGIN - 1 ) * strideWGAP ), WERR, strideWERR, offsetWERR + ( ( WBEGIN - 1 ) * strideWERR ), WORK, strideWork, offsetWork + ( ( INDWRK - 1 ) * strideWork ), IWORK, strideIWork, offsetIWork + ( ( IINDWK - 1 ) * strideIWork ), pivmin, SPDIAM, IN - 1 );
					if ( IINFO !== 0 ) {
						// Unreachable: dlarrb always returns 0 (the reference keeps the check)
						return -1;
					}

					// We also recompute the extremal gaps. W holds all eigenvalues of the unshifted matrix and must be used for computation of WGAP, the entries of WORK might stem from RRRs with different shifts. The gaps from WBEGIN-1+OLDFST to WBEGIN-1+OLDLST are correctly computed in DLARRB. However, we only allow the gaps to become greater since this is what should happen when we decrease WERR
					if ( OLDFST > 1 ) {
						WGAP[ offsetWGAP + ( ( WBEGIN + OLDFST - 3 ) * strideWGAP ) ] = maxnum( WGAP[ offsetWGAP + ( ( WBEGIN + OLDFST - 3 ) * strideWGAP ) ], w[ offsetW + ( ( WBEGIN + OLDFST - 2 ) * strideW ) ] - WERR[ offsetWERR + ( ( WBEGIN + OLDFST - 2 ) * strideWERR ) ] - w[ offsetW + ( ( WBEGIN + OLDFST - 3 ) * strideW ) ] - WERR[ offsetWERR + ( ( WBEGIN + OLDFST - 3 ) * strideWERR ) ] );
					}
					if ( WBEGIN + OLDLST - 1 < WEND ) {
						WGAP[ offsetWGAP + ( ( WBEGIN + OLDLST - 2 ) * strideWGAP ) ] = maxnum( WGAP[ offsetWGAP + ( ( WBEGIN + OLDLST - 2 ) * strideWGAP ) ], w[ offsetW + ( ( WBEGIN + OLDLST - 1 ) * strideW ) ] - WERR[ offsetWERR + ( ( WBEGIN + OLDLST - 1 ) * strideWERR ) ] - w[ offsetW + ( ( WBEGIN + OLDLST - 2 ) * strideW ) ] - WERR[ offsetWERR + ( ( WBEGIN + OLDLST - 2 ) * strideWERR ) ] );
					}

					// Each time the eigenvalues in WORK get refined, we store the newly found approximation with all shifts applied in W
					for ( J = OLDFST; J <= OLDLST; J++ ) {
						w[ offsetW + ( ( WBEGIN + J - 2 ) * strideW ) ] = WORK[ offsetWork + ( ( WBEGIN + J - 2 ) * strideWork ) ] + SIGMA;
					}
				}

				// Process the current node.
				NEWFST = OLDFST;
				for ( J = OLDFST; J <= OLDLST; J++ ) {
					if ( J === OLDLST ) {
						// We are at the right end of the cluster, this is also the boundary of the child cluster
						NEWLST = J;
					} else if ( WGAP[ offsetWGAP + ( ( WBEGIN + J - 2 ) * strideWGAP ) ] >= minrgp * abs( WORK[ offsetWork + ( ( WBEGIN + J - 2 ) * strideWork ) ] ) ) {
						// The right relative gap is big enough, the child cluster (NEWFST,..,NEWLST) is well separated from the following
						NEWLST = J;
					} else {
						// Inside a child cluster, the relative gap is not big enough.
						continue;
					}

					// Compute size of child cluster found
					NEWSIZ = NEWLST - NEWFST + 1;

					// NEWFTT is the place in Z where the new RRR or the computed eigenvector is to be stored
					if ( dol === 1 && dou === M ) {
						// Store representation at location of the leftmost evalue of the cluster
						NEWFTT = WBEGIN + NEWFST - 1;
					} else if ( WBEGIN + NEWFST - 1 < dol ) {
						// Store representation at the left end of Z array
						NEWFTT = dol - 1;
					} else if ( WBEGIN + NEWFST - 1 > dou ) {
						// Store representation at the right end of Z array
						NEWFTT = dou;
					} else {
						NEWFTT = WBEGIN + NEWFST - 1;
					}

					if ( NEWSIZ > 1 ) {
						// Current child is not a singleton but a cluster. Compute and store new representation of child.

						// Compute left and right cluster gap. LGAP and RGAP are not computed from WORK because the eigenvalue approximations may stem from RRRs different shifts. However, W hold all eigenvalues of the unshifted matrix. Still, the entries in WGAP have to be computed from WORK since the entries in W might be of the same order so that gaps are not exhibited correctly for very close eigenvalues.
						if ( NEWFST === 1 ) {
							LGAP = maxnum( ZERO, w[ offsetW + ( ( WBEGIN - 1 ) * strideW ) ] - WERR[ offsetWERR + ( ( WBEGIN - 1 ) * strideWERR ) ] - vl );
						} else {
							LGAP = WGAP[ offsetWGAP + ( ( WBEGIN + NEWFST - 3 ) * strideWGAP ) ];
						}
						RGAP = WGAP[ offsetWGAP + ( ( WBEGIN + NEWLST - 2 ) * strideWGAP ) ];

						// Compute left- and rightmost eigenvalue of child to high precision in order to shift as close as possible and obtain as large relative gaps as possible
						for ( K = 1; K <= 2; K++ ) {
							if ( K === 1 ) {
								P = INDEXW[ offsetINDEXW + ( ( WBEGIN + NEWFST - 2 ) * strideINDEXW ) ] + 1;
							} else {
								P = INDEXW[ offsetINDEXW + ( ( WBEGIN + NEWLST - 2 ) * strideINDEXW ) ] + 1;
							}
							OFFSET = INDEXW[ offsetINDEXW + ( ( WBEGIN - 1 ) * strideINDEXW ) ];
							dlarrb( IN, d, strideD, offsetD + ( ( IBEGIN - 1 ) * strideD ), WORK, strideWork, offsetWork + ( ( INDLLD + IBEGIN - 2 ) * strideWork ), P - 1, P - 1, RQTOL, RQTOL, OFFSET, WORK, strideWork, offsetWork + ( ( WBEGIN - 1 ) * strideWork ), WGAP, strideWGAP, offsetWGAP + ( ( WBEGIN - 1 ) * strideWGAP ), WERR, strideWERR, offsetWERR + ( ( WBEGIN - 1 ) * strideWERR ), WORK, strideWork, offsetWork + ( ( INDWRK - 1 ) * strideWork ), IWORK, strideIWork, offsetIWork + ( ( IINDWK - 1 ) * strideIWork ), pivmin, SPDIAM, IN - 1 );
						}

						if ( WBEGIN + NEWLST - 1 < dol || WBEGIN + NEWFST - 1 > dou ) {
							// If the cluster contains no desired eigenvalues skip the computation of that branch of the rep. tree. We could skip before the refinement of the extremal eigenvalues of the child, but then the representation tree could be different from the one when nothing is skipped. For this reason we skip at this place.
							IDONE += NEWLST - NEWFST + 1;
							NEWFST = J + 1;
							continue;
						}

						// Compute RRR of child cluster. Note that the new RRR is stored in Z
						IINFO = dlarrf( IN, d, strideD, offsetD + ( ( IBEGIN - 1 ) * strideD ), l, strideL, offsetL + ( ( IBEGIN - 1 ) * strideL ), WORK, strideWork, offsetWork + ( ( INDLD + IBEGIN - 2 ) * strideWork ), NEWFST - 1, NEWLST - 1, WORK, strideWork, offsetWork + ( ( WBEGIN - 1 ) * strideWork ), WGAP, strideWGAP, offsetWGAP + ( ( WBEGIN - 1 ) * strideWGAP ), WERR, strideWERR, offsetWERR + ( ( WBEGIN - 1 ) * strideWERR ), SPDIAM, LGAP, RGAP, pivmin, TAU, WORK, strideWork, offsetWork + ( ( INDIN1 - 1 ) * strideWork ), WORK, strideWork, offsetWork + ( ( INDIN2 - 1 ) * strideWork ), WORK, strideWork, offsetWork + ( ( INDWRK - 1 ) * strideWork ) );

						// In the complex case, DLARRF cannot write the new RRR directly into Z and needs an intermediate workspace
						for ( K = 1; K <= IN - 1; K++ ) {
							iz = 2 * ( offsetZ + ( ( IBEGIN + K - 2 ) * strideZ1 ) + ( ( NEWFTT - 1 ) * strideZ2 ) );
							Zv[ iz ] = WORK[ offsetWork + ( ( INDIN1 + K - 2 ) * strideWork ) ];
							Zv[ iz + 1 ] = ZERO;
							iz = 2 * ( offsetZ + ( ( IBEGIN + K - 2 ) * strideZ1 ) + ( NEWFTT * strideZ2 ) );
							Zv[ iz ] = WORK[ offsetWork + ( ( INDIN2 + K - 2 ) * strideWork ) ];
							Zv[ iz + 1 ] = ZERO;
						}
						iz = 2 * ( offsetZ + ( ( IEND - 1 ) * strideZ1 ) + ( ( NEWFTT - 1 ) * strideZ2 ) );
						Zv[ iz ] = WORK[ offsetWork + ( ( INDIN1 + IN - 2 ) * strideWork ) ];
						Zv[ iz + 1 ] = ZERO;
						if ( IINFO === 0 ) {
							// A new RRR for the cluster was found by DLARRF update shift and store it
							SSIGMA = SIGMA + TAU[ 0 ];
							iz = 2 * ( offsetZ + ( ( IEND - 1 ) * strideZ1 ) + ( NEWFTT * strideZ2 ) );
							Zv[ iz ] = SSIGMA;
							Zv[ iz + 1 ] = ZERO;

							// WORK() are the midpoints and WERR() the semi-width Note that the entries in W are unchanged.
							for ( K = NEWFST; K <= NEWLST; K++ ) {
								FUDGE = THREE * EPS * abs( WORK[ offsetWork + ( ( WBEGIN + K - 2 ) * strideWork ) ] );
								WORK[ offsetWork + ( ( WBEGIN + K - 2 ) * strideWork ) ] -= TAU[ 0 ];
								FUDGE += FOUR * EPS * abs( WORK[ offsetWork + ( ( WBEGIN + K - 2 ) * strideWork ) ] );

								// Fudge errors
								WERR[ offsetWERR + ( ( WBEGIN + K - 2 ) * strideWERR ) ] += FUDGE;

								// Gaps are not fudged. Provided that WERR is small when eigenvalues are close, a zero gap indicates that a new representation is needed for resolving the cluster. A fudge could lead to a wrong decision of judging eigenvalues 'separated' which in reality are not. This could have a negative impact on the orthogonality of the computed eigenvectors.
							}
							NCLUS += 1;
							K = NEWCLS + ( 2 * NCLUS );
							IWORK[ offsetIWork + ( ( K - 2 ) * strideIWork ) ] = NEWFST;
							IWORK[ offsetIWork + ( ( K - 1 ) * strideIWork ) ] = NEWLST;
						} else {
							// DLARRF found no shift on either side of the cluster (nor a fallback) that yields a representation without excessive element growth (the test case x_dlarrf_fails)
							return -2;
						}
					} else {
						// Compute eigenvector of singleton
						ITER = 0;
						TOL = FOUR * ln( IN ) * EPS;
						K = NEWFST;
						WINDEX = WBEGIN + K - 1;
						WINDMN = Math.max( WINDEX - 1, 1 );
						WINDPL = Math.min( WINDEX + 1, M );
						LAMBDA = WORK[ offsetWork + ( ( WINDEX - 1 ) * strideWork ) ];

						// Check if eigenvector computation is to be skipped
						ESKIP = ( WINDEX < dol || WINDEX > dou );
						if ( !ESKIP ) {
							LEFT = WORK[ offsetWork + ( ( WINDEX - 1 ) * strideWork ) ] - WERR[ offsetWERR + ( ( WINDEX - 1 ) * strideWERR ) ];
							RIGHT = WORK[ offsetWork + ( ( WINDEX - 1 ) * strideWork ) ] + WERR[ offsetWERR + ( ( WINDEX - 1 ) * strideWERR ) ];
							INDEIG = INDEXW[ offsetINDEXW + ( ( WINDEX - 1 ) * strideINDEXW ) ] + 1;

							// Note that since we compute the eigenpairs for a child, all eigenvalue approximations are w.r.t the same shift. In this case, the entries in WORK should be used for computing the gaps since they exhibit even very small differences in the eigenvalues, as opposed to the entries in W which might "look" the same.
							if ( K === 1 ) {
								// In the case RANGE='I' and with not much initial accuracy in LAMBDA and VL, the formula LGAP = MAX( ZERO, (SIGMA - VL) + LAMBDA ) can lead to an overestimation of the left gap and thus to inadequately early RQI 'convergence'. Prevent this by forcing a small left gap.
								LGAP = EPS * maxnum( abs( LEFT ), abs( RIGHT ) );
							} else {
								LGAP = WGAP[ offsetWGAP + ( ( WINDMN - 1 ) * strideWGAP ) ];
							}
							if ( K === IM ) {
								// In the case RANGE='I' and with not much initial accuracy in LAMBDA and VU, the formula can lead to an overestimation of the right gap and thus to inadequately early RQI 'convergence'. Prevent this by forcing a small right gap.
								RGAP = EPS * maxnum( abs( LEFT ), abs( RIGHT ) );
							} else {
								RGAP = WGAP[ offsetWGAP + ( ( WINDEX - 1 ) * strideWGAP ) ];
							}
							GAP = minnum( LGAP, RGAP );
							if ( K === 1 || K === IM ) {
								// The eigenvector support can become wrong because significant entries could be cut off due to a large GAPTOL parameter in LAR1V. Prevent this.
								GAPTOL = ZERO;
							} else {
								GAPTOL = GAP * EPS;
							}
							ISUPMN = IN;
							ISUPMX = 1;

							// Update WGAP so that it holds the minimum gap to the left or the right. This is crucial in the case where bisection is used to ensure that the eigenvalue is refined up to the required precision. The correct value is restored afterwards.
							SAVGAP = WGAP[ offsetWGAP + ( ( WINDEX - 1 ) * strideWGAP ) ];
							WGAP[ offsetWGAP + ( ( WINDEX - 1 ) * strideWGAP ) ] = GAP;

							// We want to use the Rayleigh Quotient Correction as often as possible since it converges quadratically when we are close enough to the desired eigenvalue. However, the Rayleigh Quotient can have the wrong sign and lead us away from the desired eigenvalue. In this case, the best we can do is to use bisection.
							USEDBS = false;
							USEDRQ = false;

							// Bisection is initially turned off unless it is forced
							NEEDBS = !TRYRQC;
							while ( true ) {
								// Check if bisection should be used to refine eigenvalue
								if ( NEEDBS ) {
									// Take the bisection as new iterate
									USEDBS = true;
									ITMP1 = IWORK[ offsetIWork + ( ( IINDR + WINDEX - 1 ) * strideIWork ) ];
									OFFSET = INDEXW[ offsetINDEXW + ( ( WBEGIN - 1 ) * strideINDEXW ) ];
									IINFO = dlarrb( IN, d, strideD, offsetD + ( ( IBEGIN - 1 ) * strideD ), WORK, strideWork, offsetWork + ( ( INDLLD + IBEGIN - 2 ) * strideWork ), INDEIG - 1, INDEIG - 1, ZERO, TWO * EPS, OFFSET, WORK, strideWork, offsetWork + ( ( WBEGIN - 1 ) * strideWork ), WGAP, strideWGAP, offsetWGAP + ( ( WBEGIN - 1 ) * strideWGAP ), WERR, strideWERR, offsetWERR + ( ( WBEGIN - 1 ) * strideWERR ), WORK, strideWork, offsetWork + ( ( INDWRK - 1 ) * strideWork ), IWORK, strideIWork, offsetIWork + ( ( IINDWK - 1 ) * strideIWork ), pivmin, SPDIAM, ITMP1 - 1 );
									if ( IINFO !== 0 ) {
										// Unreachable: dlarrb always returns 0 (the reference keeps the check)
										return -3;
									}
									LAMBDA = WORK[ offsetWork + ( ( WINDEX - 1 ) * strideWork ) ];

									// Reset twist index from inaccurate LAMBDA to force computation of true MINGMA
									IWORK[ offsetIWork + ( ( IINDR + WINDEX - 1 ) * strideIWork ) ] = 0;
								}

								// Given LAMBDA, compute the eigenvector.
								TWIST[ 0 ] = IWORK[ offsetIWork + ( ( IINDR + WINDEX - 1 ) * strideIWork ) ] - 1;
								zlar1v( IN, 0, IN - 1, LAMBDA, d, strideD, offsetD + ( ( IBEGIN - 1 ) * strideD ), l, strideL, offsetL + ( ( IBEGIN - 1 ) * strideL ), WORK, strideWork, offsetWork + ( ( INDLD + IBEGIN - 2 ) * strideWork ), WORK, strideWork, offsetWork + ( ( INDLLD + IBEGIN - 2 ) * strideWork ), pivmin, GAPTOL, Z, strideZ1, offsetZ + ( ( IBEGIN - 1 ) * strideZ1 ) + ( ( WINDEX - 1 ) * strideZ2 ), !USEDBS, NEGCNT, ZTZ, MINGMA, TWIST, ISUPPZ, strideISUPPZ, offsetISUPPZ + ( ( ( 2 * WINDEX ) - 2 ) * strideISUPPZ ), NRMINV, RESID, RQCORR, WORK, strideWork, offsetWork + ( ( INDWRK - 1 ) * strideWork ) );
								IWORK[ offsetIWork + ( ( IINDR + WINDEX - 1 ) * strideIWork ) ] = TWIST[ 0 ] + 1;
								if ( ITER === 0 ) {
									BSTRES = RESID[ 0 ];
									BSTW = LAMBDA;
								} else if ( RESID[ 0 ] < BSTRES ) {
									BSTRES = RESID[ 0 ];
									BSTW = LAMBDA;
								}

								// zlar1v returns a 0-based support; ISUPMN and ISUPMX are 1-based rows of the block
								ISUPMN = Math.min( ISUPMN, ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WINDEX ) - 2 ) * strideISUPPZ ) ] + 1 );
								ISUPMX = Math.max( ISUPMX, ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WINDEX ) - 1 ) * strideISUPPZ ) ] + 1 );
								ITER += 1;

								// Sin alpha <= |resid|/gap. Note that both the residual and the gap are proportional to the matrix, so ||T|| doesn't play a role in the quotient

								// Convergence test for Rayleigh-Quotient iteration (omitted if Bisection has been used)
								if ( RESID[ 0 ] > TOL * GAP && abs( RQCORR[ 0 ] ) > RQTOL * abs( LAMBDA ) && !USEDBS ) {
									// We need to check that the RQCORR update doesn't move the eigenvalue away from the desired one and towards a neighbor. -> protection with bisection
									if ( INDEIG <= NEGCNT[ 0 ] ) {
										// The wanted eigenvalue lies to the left
										SGNDEF = -ONE;
									} else {
										// The wanted eigenvalue lies to the right
										SGNDEF = ONE;
									}

									// We only use the RQCORR if it improves the the iterate reasonably.
									if ( RQCORR[ 0 ] * SGNDEF >= ZERO && LAMBDA + RQCORR[ 0 ] <= RIGHT && LAMBDA + RQCORR[ 0 ] >= LEFT ) {
										USEDRQ = true;

										// Store new midpoint of bisection interval in WORK
										if ( SGNDEF === ONE ) {
											// The current LAMBDA is on the left of the true eigenvalue
											LEFT = LAMBDA;
										} else {
											// The current LAMBDA is on the right of the true eigenvalue
											RIGHT = LAMBDA;
										}
										WORK[ offsetWork + ( ( WINDEX - 1 ) * strideWork ) ] = HALF * ( RIGHT + LEFT );

										// Take RQCORR since it has the correct sign and improves the iterate reasonably
										LAMBDA += RQCORR[ 0 ];

										// Update width of error interval
										WERR[ offsetWERR + ( ( WINDEX - 1 ) * strideWERR ) ] = HALF * ( RIGHT - LEFT );
									} else {
										NEEDBS = true;
									}
									if ( RIGHT - LEFT < RQTOL * abs( LAMBDA ) ) {
										// The eigenvalue is computed to bisection accuracy compute eigenvector and stop
										USEDBS = true;
										continue;
									} else if ( ITER < MAXITR ) {
										continue;
									} else if ( ITER === MAXITR ) {
										NEEDBS = true;
										continue;
									} else {
										// Unreachable: at ITER = MAXITR bisection is forced (NEEDBS), which sets USEDBS and so skips this branch on every later pass
										return 5;
									}
								} else {
									STP2II = false;
									if ( USEDRQ && USEDBS && BSTRES <= RESID[ 0 ] ) {
										LAMBDA = BSTW;
										STP2II = true;
									}
									if ( STP2II ) {
										// Improve error angle by second step
										TWIST[ 0 ] = IWORK[ offsetIWork + ( ( IINDR + WINDEX - 1 ) * strideIWork ) ] - 1;
										zlar1v( IN, 0, IN - 1, LAMBDA, d, strideD, offsetD + ( ( IBEGIN - 1 ) * strideD ), l, strideL, offsetL + ( ( IBEGIN - 1 ) * strideL ), WORK, strideWork, offsetWork + ( ( INDLD + IBEGIN - 2 ) * strideWork ), WORK, strideWork, offsetWork + ( ( INDLLD + IBEGIN - 2 ) * strideWork ), pivmin, GAPTOL, Z, strideZ1, offsetZ + ( ( IBEGIN - 1 ) * strideZ1 ) + ( ( WINDEX - 1 ) * strideZ2 ), !USEDBS, NEGCNT, ZTZ, MINGMA, TWIST, ISUPPZ, strideISUPPZ, offsetISUPPZ + ( ( ( 2 * WINDEX ) - 2 ) * strideISUPPZ ), NRMINV, RESID, RQCORR, WORK, strideWork, offsetWork + ( ( INDWRK - 1 ) * strideWork ) );
										IWORK[ offsetIWork + ( ( IINDR + WINDEX - 1 ) * strideIWork ) ] = TWIST[ 0 ] + 1;
									}
									WORK[ offsetWork + ( ( WINDEX - 1 ) * strideWork ) ] = LAMBDA;
								}
								break;
							}

							// Compute FP-vector support w.r.t. whole matrix
							ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WINDEX ) - 2 ) * strideISUPPZ ) ] += OLDIEN;
							ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WINDEX ) - 1 ) * strideISUPPZ ) ] += OLDIEN;
							ZFROM = ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WINDEX ) - 2 ) * strideISUPPZ ) ] + 1;
							ZTO = ISUPPZ[ offsetISUPPZ + ( ( ( 2 * WINDEX ) - 1 ) * strideISUPPZ ) ] + 1;
							ISUPMN += OLDIEN;
							ISUPMX += OLDIEN;

							// Ensure vector is ok if support in the RQI has changed
							if ( ISUPMN < ZFROM ) {
								for ( II = ISUPMN; II <= ZFROM - 1; II++ ) {
									iz = 2 * ( offsetZ + ( ( II - 1 ) * strideZ1 ) + ( ( WINDEX - 1 ) * strideZ2 ) );
									Zv[ iz ] = ZERO;
									Zv[ iz + 1 ] = ZERO;
								}
							}
							if ( ISUPMX > ZTO ) {
								for ( II = ZTO + 1; II <= ISUPMX; II++ ) {
									iz = 2 * ( offsetZ + ( ( II - 1 ) * strideZ1 ) + ( ( WINDEX - 1 ) * strideZ2 ) );
									Zv[ iz ] = ZERO;
									Zv[ iz + 1 ] = ZERO;
								}
							}
							zdscal( ZTO - ZFROM + 1, NRMINV[ 0 ], Z, strideZ1, offsetZ + ( ( ZFROM - 1 ) * strideZ1 ) + ( ( WINDEX - 1 ) * strideZ2 ) );
						}

						// Update W
						w[ offsetW + ( ( WINDEX - 1 ) * strideW ) ] = LAMBDA + SIGMA;

						// Recompute the gaps on the left and right But only allow them to become larger and not smaller (which can only happen through "bad" cancellation and doesn't reflect the theory where the initial gaps are underestimated due to WERR being too crude.)
						if ( !ESKIP ) {
							if ( K > 1 ) {
								WGAP[ offsetWGAP + ( ( WINDMN - 1 ) * strideWGAP ) ] = maxnum( WGAP[ offsetWGAP + ( ( WINDMN - 1 ) * strideWGAP ) ], w[ offsetW + ( ( WINDEX - 1 ) * strideW ) ] - WERR[ offsetWERR + ( ( WINDEX - 1 ) * strideWERR ) ] - w[ offsetW + ( ( WINDMN - 1 ) * strideW ) ] - WERR[ offsetWERR + ( ( WINDMN - 1 ) * strideWERR ) ] );
							}
							if ( WINDEX < WEND ) {
								WGAP[ offsetWGAP + ( ( WINDEX - 1 ) * strideWGAP ) ] = maxnum( SAVGAP, w[ offsetW + ( ( WINDPL - 1 ) * strideW ) ] - WERR[ offsetWERR + ( ( WINDPL - 1 ) * strideWERR ) ] - w[ offsetW + ( ( WINDEX - 1 ) * strideW ) ] - WERR[ offsetWERR + ( ( WINDEX - 1 ) * strideWERR ) ] );
							}
						}
						IDONE += 1;
					}

					// Here ends the code for the current child
					NEWFST = J + 1;
				}
			}
			NDEPTH += 1;
		}
		IBEGIN = IEND + 1;
		WBEGIN = WEND + 1;
	}
	return 0;
}


// EXPORTS //

export default zlarrv;
