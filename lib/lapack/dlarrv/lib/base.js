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

import { maxnum, minnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlar1v from '../../dlar1v/lib/base.js';
import dlarrb from '../../dlarrb/lib/base.js';
import dlarrf from '../../dlarrf/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dscal from '../../../blas/dscal/lib/base.js';


// VARIABLES //

const EPS = dlamch( 'precision' );
const MAXITR = 10;
const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const THREE = 3.0;
const FOUR = 4.0;
const HALF = 0.5;

// Scalar outputs of DLARRF and DLAR1V (module-level, CONVENTIONS X12):
const TAU = new Float64Array( 1 );
const NEGCNT = new Int32Array( 1 );
const ZTZ = new Float64Array( 1 );
const MINGMA = new Float64Array( 1 );
const NRMINV = new Float64Array( 1 );
const RESID = new Float64Array( 1 );
const RQCORR = new Float64Array( 1 );
const TWISTR = new Int32Array( 1 );


// MAIN //

/**
* Computes the eigenvectors of the tridiagonal matrix `T = L*D*L^T` given `L`, `D` and approximations to the eigenvalues of `L*D*L^T`.
*
* ## Notes
*
* -   The input eigenvalues (and the root representations in `d` and `l`) should have been computed by `dlarre`.
* -   The index arrays `ISPLIT`, `IBLOCK`, `INDEXW` and `ISUPPZ` are 0-based (the reference's are 1-based); the scalars `dol` and `dou` are 0-based too.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {number} vl - lower bound of the interval that contains the desired eigenvalues (used for the left gap of the first eigenvalue)
* @param {number} vu - upper bound of the interval that contains the desired eigenvalues (not used by this implementation)
* @param {Float64Array} d - on entry, the `N` diagonal elements of the diagonal factor `D` of each root representation; may be overwritten on exit
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} l - on entry, the subdiagonal elements of the unit bidiagonal factor `L`, with the shift of each block's root representation (from `dlarre`) stored at the block's last element; overwritten on exit
* @param {integer} strideL - stride length for `l`
* @param {NonNegativeInteger} offsetL - starting index for `l`
* @param {number} pivmin - minimum pivot allowed in the Sturm sequence
* @param {Int32Array} ISPLIT - splitting points, 0-based (the reference's are 1-based): block `k` ends at row `ISPLIT[k]`
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} offsetISPLIT - starting index for `ISPLIT`
* @param {NonNegativeInteger} M - total number of input eigenvalues (`0 <= M <= N`)
* @param {integer} dol - first index (0-based) of the eigenvectors to compute; `0` for all
* @param {integer} dou - last index (0-based) of the eigenvectors to compute; `M-1` for all
* @param {number} minrgp - minimum relative gap separating clusters from singletons
* @param {number} rtol1 - relative tolerance for bisection with respect to the gap
* @param {number} rtol2 - relative tolerance for bisection with respect to the eigenvalue's magnitude
* @param {Float64Array} w - on entry, the `M` approximate eigenvalues relative to each block's root shift, grouped by block and ascending within a block; on exit, the refined eigenvalues of `T`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} WERR - semiwidths of the uncertainty intervals of the eigenvalues in `w` (updated on exit)
* @param {integer} strideWERR - stride length for `WERR`
* @param {NonNegativeInteger} offsetWERR - starting index for `WERR`
* @param {Float64Array} WGAP - separation of each eigenvalue from its right neighbor (updated on exit)
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {NonNegativeInteger} offsetWGAP - starting index for `WGAP`
* @param {Int32Array} IBLOCK - block of each eigenvalue, 0-based (the reference's are 1-based): `IBLOCK[i] = 0` if `w[i]` belongs to the first block
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {NonNegativeInteger} offsetIBLOCK - starting index for `IBLOCK`
* @param {Int32Array} INDEXW - index of each eigenvalue within its block, 0-based (the reference's are 1-based)
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {NonNegativeInteger} offsetINDEXW - starting index for `INDEXW`
* @param {Float64Array} GERS - the `N` Gershgorin intervals `(GERS[2i], GERS[2i+1])` of the unshifted matrix
* @param {integer} strideGERS - stride length for `GERS`
* @param {NonNegativeInteger} offsetGERS - starting index for `GERS`
* @param {Float64Array} Z - output `N`-by-`max(1,M)` matrix: column `i` holds the orthonormal eigenvector of `w[i]`
* @param {integer} strideZ1 - stride of the first dimension of `Z`
* @param {integer} strideZ2 - stride of the second dimension of `Z`
* @param {NonNegativeInteger} offsetZ - starting index for `Z`
* @param {Int32Array} ISUPPZ - output (length `2*max(1,M)`): support of the eigenvectors, 0-based rows (the reference's are 1-based): eigenvector `i` is nonzero only in rows `ISUPPZ[2i]` through `ISUPPZ[2i+1]`
* @param {integer} strideISUPPZ - stride length for `ISUPPZ`
* @param {NonNegativeInteger} offsetISUPPZ - starting index for `ISUPPZ`
* @param {Float64Array} WORK - workspace of length `12*N`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace of length `7*N`
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code: `0` on success; `-1`, `-2` or `-3` if `dlarrb`, `dlarrf` or `dlarrb` (single eigenvalue) signaled a problem; `5` if the Rayleigh quotient iteration failed to converge in `MAXITR` steps
*
* @example
* import dlarrv from '@rreusser/blahpack/lapack/dlarrv';
*
* // A diagonal 3-by-3 matrix: three 1-by-1 blocks with zero shifts
* var d = new Float64Array( [ 1.0, 3.0, 5.0 ] );
* var l = new Float64Array( [ 0.0, 0.0, 0.0 ] );
* var w = new Float64Array( [ 1.0, 3.0, 5.0 ] );
* var WERR = new Float64Array( 3 );
* var WGAP = new Float64Array( [ 2.0, 2.0, 0.0 ] );
* var ISPLIT = new Int32Array( [ 0, 1, 2 ] );
* var IBLOCK = new Int32Array( [ 0, 1, 2 ] );
* var INDEXW = new Int32Array( [ 0, 0, 0 ] );
* var GERS = new Float64Array( [ 1.0, 1.0, 3.0, 3.0, 5.0, 5.0 ] );
* var Z = new Float64Array( 9 );
* var ISUPPZ = new Int32Array( 6 );
*
* var info = dlarrv.strided( 3, 0.0, 6.0, d, 1, 0, l, 1, 0, 2.2e-308, ISPLIT, 1, 0, 3, 1, 3, 1.0e-3, 1.0e-8, 1.0e-10, w, 1, 0, WERR, 1, 0, WGAP, 1, 0, IBLOCK, 1, 0, INDEXW, 1, 0, GERS, 1, 0, Z, 1, 3, 0, ISUPPZ, 1, 0, new Float64Array( 36 ), 1, 0, new Int32Array( 21 ), 1, 0 );
* // returns 0
*
* // Z => <Float64Array>[ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0 ]
*/
function dlarrv( N, vl, vu, d, strideD, offsetD, l, strideL, offsetL, pivmin, ISPLIT, strideISPLIT, offsetISPLIT, M, dol, dou, minrgp, rtol1, rtol2, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, Z, strideZ1, strideZ2, offsetZ, ISUPPZ, strideISUPPZ, offsetISUPPZ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let stp2ii, tryrqc, usedbs, usedrq, needbs, eskip, iinfo, ibegin, iend;
	let wbegin, wend, oldien, idone, ndepth, parity, nclus, oldncl;
	let oldcls, newcls, oldfst, oldlst, newfst, newlst, newsiz, newftt;
	let offset, isupmn, isupmx, windex, windmn, windpl, indeig, zfrom, zto;
	let itmp1, iter, jblk, nblk, gl, gu, spdiam, sigma, ssigma, lgap, rgap;
	let lambda = 0;
	let bstres = 0;
	let bstw = 0;
	let savgap = 0;
	let gap, gaptol, left, right, sgndef;
	let fudge, tol, tmp, im, IN, p, i, j, k, ii, jj;

	// dol and dou are 0-based (CONVENTIONS S12); the body indexes 1-based, as the reference does
	dol += 1;
	dou += 1;

	if ( N <= 0 || M <= 0 ) {
		return 0;
	}

	// One-based views: X(i) is X[ bX + (i*strideX) ], Z(i,j) is Z[ bZ + (i*strideZ1) + (j*strideZ2) ].
	const bD = offsetD - strideD;
	const bL = offsetL - strideL;
	const bW = offsetW - strideW;
	const bWERR = offsetWERR - strideWERR;
	const bWGAP = offsetWGAP - strideWGAP;
	const bGERS = offsetGERS - strideGERS;
	const bISPLIT = offsetISPLIT - strideISPLIT;
	const bIBLOCK = offsetIBLOCK - strideIBLOCK;
	const bINDEXW = offsetINDEXW - strideINDEXW;
	const bISUPPZ = offsetISUPPZ - strideISUPPZ;
	const bWORK = offsetWork - strideWork;
	const bIWORK = offsetIWork - strideIWork;
	const bZ = offsetZ - strideZ1 - strideZ2;

	// Partition of WORK (1-based): eigenvalue copies at 1..N, L*D at INDLD, L*D*L at INDLLD, scratch for the callees at INDWRK
	const INDLD = N + 1;
	const INDLLD = ( 2 * N ) + 1;
	const INDWRK = ( 3 * N ) + 1;
	const MINWSIZE = 12 * N;
	for ( i = 1; i <= MINWSIZE; i++ ) {
		WORK[ bWORK + ( i * strideWork ) ] = ZERO;
	}

	// Partition of IWORK (1-based): twist indices at IINDR, two cluster lists at IINDC1 and IINDC2, scratch for DLARRB at IINDWK. The twist entries keep the reference's 1-based values (0 = not yet chosen); the calls to DLAR1V convert
	const IINDR = 0;
	const IINDC1 = N;
	const IINDC2 = 2 * N;
	const IINDWK = ( 3 * N ) + 1;
	const MINIWSIZE = 7 * N;
	for ( i = 1; i <= MINIWSIZE; i++ ) {
		IWORK[ bIWORK + ( i * strideIWork ) ] = 0;
	}

	// The columns of Z used: DOL-1 to DOU+1 (as storage for the representations of the children)
	let zusedl = 1;
	if ( dol > 1 ) {
		zusedl = dol - 1;
	}
	let zusedu = M;
	if ( dou < M ) {
		zusedu = dou + 1;
	}
	const zusedw = zusedu - zusedl + 1;

	dlaset( 'all', N, zusedw, ZERO, ZERO, Z, strideZ1, strideZ2, bZ + strideZ1 + ( zusedl * strideZ2 ) );

	const eps = EPS;
	const rqtol = TWO * eps;

	// Rayleigh quotient correction is tried first
	tryrqc = true;

	if ( !( dol === 1 && dou === M ) ) {
		// Only selected eigenpairs are computed: the eigenvalues must be refined by bisection to full accuracy
		rtol1 = FOUR * eps;
		rtol2 = FOUR * eps;
	}

	// The entries WBEGIN:WEND of W, WERR, WGAP hold the eigenvalues of the current block; IBEGIN:IEND its rows (the reference also counts the computed eigenvectors in DONE, which it never reads)
	ibegin = 1;
	wbegin = 1;
	nblk = IBLOCK[ bIBLOCK + ( M * strideIBLOCK ) ] + 1;
	for ( jblk = 1; jblk <= nblk; jblk++ ) {
		iend = ISPLIT[ bISPLIT + ( jblk * strideISPLIT ) ] + 1;
		sigma = l[ bL + ( iend * strideL ) ];

		// Find the eigenvalues of the current block
		wend = wbegin - 1;
		while ( wend < M && IBLOCK[ bIBLOCK + ( ( wend + 1 ) * strideIBLOCK ) ] + 1 === jblk ) {
			wend += 1;
		}
		if ( wend < wbegin ) {
			ibegin = iend + 1;
			continue;
		} else if ( wend < dol || wbegin > dou ) {
			ibegin = iend + 1;
			wbegin = wend + 1;
			continue;
		}

		// Spectral diameter of the block from its Gershgorin intervals
		gl = GERS[ bGERS + ( ( ( 2 * ibegin ) - 1 ) * strideGERS ) ];
		gu = GERS[ bGERS + ( ( 2 * ibegin ) * strideGERS ) ];
		for ( i = ibegin + 1; i <= iend; i++ ) {
			gl = minnum( GERS[ bGERS + ( ( ( 2 * i ) - 1 ) * strideGERS ) ], gl );
			gu = maxnum( GERS[ bGERS + ( ( 2 * i ) * strideGERS ) ], gu );
		}
		spdiam = gu - gl;

		// OLDIEN is the last index of the previous block
		oldien = ibegin - 1;

		// Size of the current block and number of its eigenvalues
		IN = iend - ibegin + 1;
		im = wend - wbegin + 1;

		// A 1x1 block
		if ( ibegin === iend ) {
			Z[ bZ + ( ibegin * strideZ1 ) + ( wbegin * strideZ2 ) ] = ONE;
			ISUPPZ[ bISUPPZ + ( ( ( 2 * wbegin ) - 1 ) * strideISUPPZ ) ] = ibegin - 1;
			ISUPPZ[ bISUPPZ + ( ( 2 * wbegin ) * strideISUPPZ ) ] = ibegin - 1;
			w[ bW + ( wbegin * strideW ) ] += sigma;
			WORK[ bWORK + ( wbegin * strideWork ) ] = w[ bW + ( wbegin * strideW ) ];
			ibegin = iend + 1;
			wbegin += 1;
			continue;
		}

		// The desired (shifted) eigenvalues are stored in W(WBEGIN:WEND); keep a copy in WORK and store the unshifted eigenvalues in W
		dcopy( im, w, strideW, bW + ( wbegin * strideW ), WORK, strideWork, bWORK + ( wbegin * strideWork ) );
		for ( i = 1; i <= im; i++ ) {
			w[ bW + ( ( wbegin + i - 1 ) * strideW ) ] += sigma;
		}

		// Initialize the cluster list with the whole block
		ndepth = 0;
		parity = 1;
		nclus = 1;
		IWORK[ bIWORK + ( ( IINDC1 + 1 ) * strideIWork ) ] = 1;
		IWORK[ bIWORK + ( ( IINDC1 + 2 ) * strideIWork ) ] = im;

		// IDONE is the number of eigenvectors already computed in the current block
		idone = 0;

		// Process the clusters of the current depth level until all eigenvectors of the block are computed
		while ( idone < im ) {
			// This is a crude protection against infinitely deep trees (each level resolves at least one eigenvalue, so no input reaches it)
			if ( ndepth > M ) {
				return -2;
			}
			oldncl = nclus;
			nclus = 0;
			parity = 1 - parity;
			if ( parity === 0 ) {
				oldcls = IINDC1;
				newcls = IINDC2;
			} else {
				oldcls = IINDC2;
				newcls = IINDC1;
			}

			// Process the clusters on the current level
			for ( i = 1; i <= oldncl; i++ ) {
				j = oldcls + ( 2 * i );

				// OLDFST, OLDLST: first and last index of the cluster in W(WBEGIN:WEND)
				oldfst = IWORK[ bIWORK + ( ( j - 1 ) * strideIWork ) ];
				oldlst = IWORK[ bIWORK + ( j * strideIWork ) ];
				if ( ndepth > 0 ) {
					// Retrieve the representation of the cluster from the columns of Z where its parent stored it
					if ( dol === 1 && dou === M ) {
						// Only when computing all eigenvectors can the representation be stored in the parent's column
						j = wbegin + oldfst - 1;
					} else if ( wbegin + oldfst - 1 < dol ) {
						// Representation stored in column DOL-1
						j = dol - 1;
					} else if ( wbegin + oldfst - 1 > dou ) {
						// Representation stored in column DOU (unreachable: a cluster starting after DOU is skipped, so it never gets a representation to retrieve)
						j = dou;
					} else {
						j = wbegin + oldfst - 1;
					}
					dcopy( IN, Z, strideZ1, bZ + ( ibegin * strideZ1 ) + ( j * strideZ2 ), d, strideD, bD + ( ibegin * strideD ) );
					dcopy( IN - 1, Z, strideZ1, bZ + ( ibegin * strideZ1 ) + ( ( j + 1 ) * strideZ2 ), l, strideL, bL + ( ibegin * strideL ) );
					sigma = Z[ bZ + ( iend * strideZ1 ) + ( ( j + 1 ) * strideZ2 ) ];

					// Zero the two columns again
					dlaset( 'all', IN, 2, ZERO, ZERO, Z, strideZ1, strideZ2, bZ + ( ibegin * strideZ1 ) + ( j * strideZ2 ) );
				}

				// Compute D*L and D*L*L of the current representation
				for ( jj = ibegin; jj <= iend - 1; jj++ ) {
					tmp = d[ bD + ( jj * strideD ) ] * l[ bL + ( jj * strideL ) ];
					WORK[ bWORK + ( ( INDLD - 1 + jj ) * strideWork ) ] = tmp;
					WORK[ bWORK + ( ( INDLLD - 1 + jj ) * strideWork ) ] = tmp * l[ bL + ( jj * strideL ) ];
				}

				if ( ndepth > 0 ) {
					// P and Q are the indices of the first and last eigenvalue of the cluster within the block (1-based)
					p = INDEXW[ bINDEXW + ( ( wbegin - 1 + oldfst ) * strideINDEXW ) ] + 1;
					const q = INDEXW[ bINDEXW + ( ( wbegin - 1 + oldlst ) * strideINDEXW ) ] + 1;

					// Offset for the arrays WORK, WGAP and WERR: the 0-based INDEXW(WBEGIN) is the reference's INDEXW(WBEGIN)-1
					offset = INDEXW[ bINDEXW + ( wbegin * strideINDEXW ) ];

					// Perform limited bisection (if necessary) to get approximate eigenvalues to the precision needed
					iinfo = dlarrb( IN, d, strideD, bD + ( ibegin * strideD ), WORK, strideWork, bWORK + ( ( INDLLD + ibegin - 1 ) * strideWork ), p - 1, q - 1, rtol1, rtol2, offset, WORK, strideWork, bWORK + ( wbegin * strideWork ), WGAP, strideWGAP, bWGAP + ( wbegin * strideWGAP ), WERR, strideWERR, bWERR + ( wbegin * strideWERR ), WORK, strideWork, bWORK + ( INDWRK * strideWork ), IWORK, strideIWork, bIWORK + ( IINDWK * strideIWork ), pivmin, spdiam, IN - 1 );
					if ( iinfo !== 0 ) {
						// Unreachable: DLARRB always returns 0
						return -1;
					}

					// The gaps of the cluster's extremal eigenvalues may need updating
					if ( oldfst > 1 ) {
						WGAP[ bWGAP + ( ( wbegin + oldfst - 2 ) * strideWGAP ) ] = maxnum( WGAP[ bWGAP + ( ( wbegin + oldfst - 2 ) * strideWGAP ) ], w[ bW + ( ( wbegin + oldfst - 1 ) * strideW ) ] - WERR[ bWERR + ( ( wbegin + oldfst - 1 ) * strideWERR ) ] - w[ bW + ( ( wbegin + oldfst - 2 ) * strideW ) ] - WERR[ bWERR + ( ( wbegin + oldfst - 2 ) * strideWERR ) ] );
					}
					if ( wbegin + oldlst - 1 < wend ) {
						WGAP[ bWGAP + ( ( wbegin + oldlst - 1 ) * strideWGAP ) ] = maxnum( WGAP[ bWGAP + ( ( wbegin + oldlst - 1 ) * strideWGAP ) ], w[ bW + ( ( wbegin + oldlst ) * strideW ) ] - WERR[ bWERR + ( ( wbegin + oldlst ) * strideWERR ) ] - w[ bW + ( ( wbegin + oldlst - 1 ) * strideW ) ] - WERR[ bWERR + ( ( wbegin + oldlst - 1 ) * strideWERR ) ] );
					}

					// Each time the eigenvalues in WORK get refined, store the newly found approximation with all shifts applied in W
					for ( jj = oldfst; jj <= oldlst; jj++ ) {
						w[ bW + ( ( wbegin + jj - 1 ) * strideW ) ] = WORK[ bWORK + ( ( wbegin + jj - 1 ) * strideWork ) ] + sigma;
					}
				}

				// Process the current node: split it into children (singletons and clusters)
				newfst = oldfst;
				for ( jj = oldfst; jj <= oldlst; jj++ ) {
					if ( jj === oldlst ) {
						// The last eigenvalue of the cluster ends a child
						newlst = jj;
					} else if ( WGAP[ bWGAP + ( ( wbegin + jj - 1 ) * strideWGAP ) ] >= minrgp * Math.abs( WORK[ bWORK + ( ( wbegin + jj - 1 ) * strideWork ) ] ) ) {
						// The right relative gap is big enough: the child cluster (NEWFST,..,NEWLST) is well separated from the following
						newlst = jj;
					} else {
						// Inside a child cluster: the relative gap is not big enough
						continue;
					}

					// Size of the child cluster
					newsiz = newlst - newfst + 1;

					// NEWFTT is the place in Z where the new RRR or the computed eigenvector is to be stored
					if ( dol === 1 && dou === M ) {
						newftt = wbegin + newfst - 1;
					} else if ( wbegin + newfst - 1 < dol ) {
						newftt = dol - 1;
					} else if ( wbegin + newfst - 1 > dou ) {
						newftt = dou;
					} else {
						newftt = wbegin + newfst - 1;
					}

					if ( newsiz > 1 ) {
						// The current child is not a singleton but a cluster: compute its left and right gaps
						if ( newfst === 1 ) {
							lgap = maxnum( ZERO, w[ bW + ( wbegin * strideW ) ] - WERR[ bWERR + ( wbegin * strideWERR ) ] - vl );
						} else {
							lgap = WGAP[ bWGAP + ( ( wbegin + newfst - 2 ) * strideWGAP ) ];
						}
						rgap = WGAP[ bWGAP + ( ( wbegin + newlst - 1 ) * strideWGAP ) ];

						// Refine the extremal eigenvalues of the child to the precision needed by DLARRF
						for ( k = 1; k <= 2; k++ ) {
							if ( k === 1 ) {
								p = INDEXW[ bINDEXW + ( ( wbegin - 1 + newfst ) * strideINDEXW ) ] + 1;
							} else {
								p = INDEXW[ bINDEXW + ( ( wbegin - 1 + newlst ) * strideINDEXW ) ] + 1;
							}
							offset = INDEXW[ bINDEXW + ( wbegin * strideINDEXW ) ];
							dlarrb( IN, d, strideD, bD + ( ibegin * strideD ), WORK, strideWork, bWORK + ( ( INDLLD + ibegin - 1 ) * strideWork ), p - 1, p - 1, rqtol, rqtol, offset, WORK, strideWork, bWORK + ( wbegin * strideWork ), WGAP, strideWGAP, bWGAP + ( wbegin * strideWGAP ), WERR, strideWERR, bWERR + ( wbegin * strideWERR ), WORK, strideWork, bWORK + ( INDWRK * strideWork ), IWORK, strideIWork, bIWORK + ( IINDWK * strideIWork ), pivmin, spdiam, IN - 1 );
						}

						if ( wbegin + newlst - 1 < dol || wbegin + newfst - 1 > dou ) {
							// If the cluster contains no desired eigenvalues, skip its computation
							idone = idone + newlst - newfst + 1;
						} else {
							// Compute the RRR of the child cluster; it is stored in columns NEWFTT and NEWFTT+1 of Z
							iinfo = dlarrf( IN, d, strideD, bD + ( ibegin * strideD ), l, strideL, bL + ( ibegin * strideL ), WORK, strideWork, bWORK + ( ( INDLD + ibegin - 1 ) * strideWork ), newfst - 1, newlst - 1, WORK, strideWork, bWORK + ( wbegin * strideWork ), WGAP, strideWGAP, bWGAP + ( wbegin * strideWGAP ), WERR, strideWERR, bWERR + ( wbegin * strideWERR ), spdiam, lgap, rgap, pivmin, TAU, Z, strideZ1, bZ + ( ibegin * strideZ1 ) + ( newftt * strideZ2 ), Z, strideZ1, bZ + ( ibegin * strideZ1 ) + ( ( newftt + 1 ) * strideZ2 ), WORK, strideWork, bWORK + ( INDWRK * strideWork ) );
							if ( iinfo === 0 ) {
								// A new RRR for the cluster was found: store the shift in the last element of the L column
								ssigma = sigma + TAU[ 0 ];
								Z[ bZ + ( iend * strideZ1 ) + ( ( newftt + 1 ) * strideZ2 ) ] = ssigma;

								// WORK holds the eigenvalues relative to the new shift; the error bounds grow by the rounding of the shift
								for ( k = newfst; k <= newlst; k++ ) {
									fudge = THREE * eps * Math.abs( WORK[ bWORK + ( ( wbegin + k - 1 ) * strideWork ) ] );
									WORK[ bWORK + ( ( wbegin + k - 1 ) * strideWork ) ] -= TAU[ 0 ];
									fudge += FOUR * eps * Math.abs( WORK[ bWORK + ( ( wbegin + k - 1 ) * strideWork ) ] );
									WERR[ bWERR + ( ( wbegin + k - 1 ) * strideWERR ) ] += fudge;
								}
								nclus += 1;
								k = newcls + ( 2 * nclus );
								IWORK[ bIWORK + ( ( k - 1 ) * strideIWork ) ] = newfst;
								IWORK[ bIWORK + ( k * strideIWork ) ] = newlst;
							} else {
								return -2;
							}
						}
					} else {
						// Compute the eigenvector of a singleton
						iter = 0;
						tol = FOUR * Math.log( IN ) * eps;
						k = newfst;
						windex = wbegin + k - 1;
						windmn = Math.max( windex - 1, 1 );
						windpl = Math.min( windex + 1, M );
						lambda = WORK[ bWORK + ( windex * strideWork ) ];

						// Check if the eigenvector computation is to be skipped
						eskip = ( windex < dol || windex > dou );
						if ( !eskip ) {
							left = WORK[ bWORK + ( windex * strideWork ) ] - WERR[ bWERR + ( windex * strideWERR ) ];
							right = WORK[ bWORK + ( windex * strideWork ) ] + WERR[ bWERR + ( windex * strideWERR ) ];
							indeig = INDEXW[ bINDEXW + ( windex * strideINDEXW ) ] + 1;

							// The gaps: the left gap of the leftmost and the right gap of the rightmost eigenvalue are estimated from the eigenvalue
							if ( k === 1 ) {
								lgap = eps * maxnum( Math.abs( left ), Math.abs( right ) );
							} else {
								lgap = WGAP[ bWGAP + ( windmn * strideWGAP ) ];
							}
							if ( k === im ) {
								rgap = eps * maxnum( Math.abs( left ), Math.abs( right ) );
							} else {
								rgap = WGAP[ bWGAP + ( windex * strideWGAP ) ];
							}
							gap = minnum( lgap, rgap );
							if ( k === 1 || k === im ) {
								// The eigenvector support can become wrong because significant entries could be cut off due to a large GAPTOL parameter in DLAR1V
								gaptol = ZERO;
							} else {
								gaptol = gap * eps;
							}
							isupmn = IN;
							isupmx = 1;

							// Update WGAP so that it holds the minimum gap to the left or the right (needed by DLARRB); restored below
							savgap = WGAP[ bWGAP + ( windex * strideWGAP ) ];
							WGAP[ bWGAP + ( windex * strideWGAP ) ] = gap;

							// Possibly several iterations of Rayleigh quotient correction or bisection until the vector is accurate
							usedbs = false;
							usedrq = false;
							needbs = !tryrqc;
							while ( true ) {
								if ( needbs ) {
									// Take the bisection as the new iterate
									usedbs = true;
									itmp1 = IWORK[ bIWORK + ( ( IINDR + windex ) * strideIWork ) ];
									offset = INDEXW[ bINDEXW + ( wbegin * strideINDEXW ) ];
									iinfo = dlarrb( IN, d, strideD, bD + ( ibegin * strideD ), WORK, strideWork, bWORK + ( ( INDLLD + ibegin - 1 ) * strideWork ), indeig - 1, indeig - 1, ZERO, TWO * eps, offset, WORK, strideWork, bWORK + ( wbegin * strideWork ), WGAP, strideWGAP, bWGAP + ( wbegin * strideWGAP ), WERR, strideWERR, bWERR + ( wbegin * strideWERR ), WORK, strideWork, bWORK + ( INDWRK * strideWork ), IWORK, strideIWork, bIWORK + ( IINDWK * strideIWork ), pivmin, spdiam, itmp1 - 1 );
									if ( iinfo !== 0 ) {
										// Unreachable: DLARRB always returns 0
										return -3;
									}
									lambda = WORK[ bWORK + ( windex * strideWork ) ];

									// Reset the twist index from the inaccurate LAMBDA to force the computation of the true MINGMA
									IWORK[ bIWORK + ( ( IINDR + windex ) * strideIWork ) ] = 0;
								}

								// Given LAMBDA, compute the eigenvector
								TWISTR[ 0 ] = IWORK[ bIWORK + ( ( IINDR + windex ) * strideIWork ) ] - 1;
								dlar1v( IN, 0, IN - 1, lambda, d, strideD, bD + ( ibegin * strideD ), l, strideL, bL + ( ibegin * strideL ), WORK, strideWork, bWORK + ( ( INDLD + ibegin - 1 ) * strideWork ), WORK, strideWork, bWORK + ( ( INDLLD + ibegin - 1 ) * strideWork ), pivmin, gaptol, Z, strideZ1, bZ + ( ibegin * strideZ1 ) + ( windex * strideZ2 ), !usedbs, NEGCNT, ZTZ, MINGMA, TWISTR, ISUPPZ, strideISUPPZ, bISUPPZ + ( ( ( 2 * windex ) - 1 ) * strideISUPPZ ), NRMINV, RESID, RQCORR, WORK, strideWork, bWORK + ( INDWRK * strideWork ) );
								IWORK[ bIWORK + ( ( IINDR + windex ) * strideIWork ) ] = TWISTR[ 0 ] + 1;
								if ( iter === 0 ) {
									bstres = RESID[ 0 ];
									bstw = lambda;
								} else if ( RESID[ 0 ] < bstres ) {
									bstres = RESID[ 0 ];
									bstw = lambda;
								}

								// DLAR1V's support is 0-based; ISUPMN and ISUPMX are 1-based
								isupmn = Math.min( isupmn, ISUPPZ[ bISUPPZ + ( ( ( 2 * windex ) - 1 ) * strideISUPPZ ) ] + 1 );
								isupmx = Math.max( isupmx, ISUPPZ[ bISUPPZ + ( ( 2 * windex ) * strideISUPPZ ) ] + 1 );
								iter += 1;

								// Convergence test for Rayleigh quotient iteration (omitted if bisection was used)
								if ( RESID[ 0 ] > tol * gap && Math.abs( RQCORR[ 0 ] ) > rqtol * Math.abs( lambda ) && !usedbs ) {
									// Use the sign of RQCORR and the eigenvalue's position relative to NEGCNT to decide on which side the eigenvalue lies
									if ( indeig <= NEGCNT[ 0 ] ) {
										// The wanted eigenvalue lies to the left
										sgndef = -ONE;
									} else {
										// The wanted eigenvalue lies to the right
										sgndef = ONE;
									}

									// Only use the Rayleigh quotient correction if it improves the iterate and stays inside the interval
									if ( RQCORR[ 0 ] * sgndef >= ZERO && lambda + RQCORR[ 0 ] <= right && lambda + RQCORR[ 0 ] >= left ) {
										usedrq = true;

										// Store the new midpoint of the bisection interval in WORK
										if ( sgndef === ONE ) {
											// The current LAMBDA is on the left of the true eigenvalue
											left = lambda;
										} else {
											// The current LAMBDA is on the right of the true eigenvalue
											right = lambda;
										}
										WORK[ bWORK + ( windex * strideWork ) ] = HALF * ( right + left );

										// Take the Rayleigh quotient correction as the new iterate
										lambda += RQCORR[ 0 ];

										// Update the error estimate
										WERR[ bWERR + ( windex * strideWERR ) ] = HALF * ( right - left );
									} else {
										needbs = true;
									}
									if ( right - left < rqtol * Math.abs( lambda ) ) {
										// The eigenvalue is computed to bisection accuracy: compute the eigenvector and stop
										usedbs = true;
										continue;
									} else if ( iter < MAXITR ) {
										continue;
									} else if ( iter === MAXITR ) {
										needbs = true;
										continue;
									} else {
										// Unreachable: once ITER = MAXITR the next pass uses bisection (USEDBS) and leaves the loop
										return 5;
									}
								} else {
									stp2ii = false;
									if ( usedrq && usedbs && bstres <= RESID[ 0 ] ) {
										lambda = bstw;
										stp2ii = true;
									}
									if ( stp2ii ) {
										// Improve the error angle by a second step
										TWISTR[ 0 ] = IWORK[ bIWORK + ( ( IINDR + windex ) * strideIWork ) ] - 1;
										dlar1v( IN, 0, IN - 1, lambda, d, strideD, bD + ( ibegin * strideD ), l, strideL, bL + ( ibegin * strideL ), WORK, strideWork, bWORK + ( ( INDLD + ibegin - 1 ) * strideWork ), WORK, strideWork, bWORK + ( ( INDLLD + ibegin - 1 ) * strideWork ), pivmin, gaptol, Z, strideZ1, bZ + ( ibegin * strideZ1 ) + ( windex * strideZ2 ), !usedbs, NEGCNT, ZTZ, MINGMA, TWISTR, ISUPPZ, strideISUPPZ, bISUPPZ + ( ( ( 2 * windex ) - 1 ) * strideISUPPZ ), NRMINV, RESID, RQCORR, WORK, strideWork, bWORK + ( INDWRK * strideWork ) );
										IWORK[ bIWORK + ( ( IINDR + windex ) * strideIWork ) ] = TWISTR[ 0 ] + 1;
									}
									WORK[ bWORK + ( windex * strideWork ) ] = lambda;
									break;
								}
							}

							// Compute the FP vector: solve N^T v = e_r; the support is shifted from the block to the matrix
							ISUPPZ[ bISUPPZ + ( ( ( 2 * windex ) - 1 ) * strideISUPPZ ) ] += oldien;
							ISUPPZ[ bISUPPZ + ( ( 2 * windex ) * strideISUPPZ ) ] += oldien;
							zfrom = ISUPPZ[ bISUPPZ + ( ( ( 2 * windex ) - 1 ) * strideISUPPZ ) ] + 1;
							zto = ISUPPZ[ bISUPPZ + ( ( 2 * windex ) * strideISUPPZ ) ] + 1;
							isupmn += oldien;
							isupmx += oldien;

							// Ensure the vector is zero outside its support (it may have been computed with a larger support before)
							if ( isupmn < zfrom ) {
								for ( ii = isupmn; ii <= zfrom - 1; ii++ ) {
									Z[ bZ + ( ii * strideZ1 ) + ( windex * strideZ2 ) ] = ZERO;
								}
							}
							if ( isupmx > zto ) {
								for ( ii = zto + 1; ii <= isupmx; ii++ ) {
									Z[ bZ + ( ii * strideZ1 ) + ( windex * strideZ2 ) ] = ZERO;
								}
							}
							dscal( zto - zfrom + 1, NRMINV[ 0 ], Z, strideZ1, bZ + ( zfrom * strideZ1 ) + ( windex * strideZ2 ) );
						}

						// Update W
						w[ bW + ( windex * strideW ) ] = lambda + sigma;

						// Recompute the gaps on the left and right; on the right only the gap to the next singleton can be checked
						if ( !eskip ) {
							if ( k > 1 ) {
								WGAP[ bWGAP + ( windmn * strideWGAP ) ] = maxnum( WGAP[ bWGAP + ( windmn * strideWGAP ) ], w[ bW + ( windex * strideW ) ] - WERR[ bWERR + ( windex * strideWERR ) ] - w[ bW + ( windmn * strideW ) ] - WERR[ bWERR + ( windmn * strideWERR ) ] );
							}
							if ( windex < wend ) {
								WGAP[ bWGAP + ( windex * strideWGAP ) ] = maxnum( savgap, w[ bW + ( windpl * strideW ) ] - WERR[ bWERR + ( windpl * strideWERR ) ] - w[ bW + ( windex * strideW ) ] - WERR[ bWERR + ( windex * strideWERR ) ] );
							}
						}
						idone += 1;
					}

					// Here ends the code for the current child
					newfst = jj + 1;
				}
			}
			ndepth += 1;
		}
		ibegin = iend + 1;
		wbegin = wend + 1;
	}
	return 0;
}


// EXPORTS //

export default dlarrv;
