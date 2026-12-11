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

import dlaexc from '../../dlaexc/lib/base.js';


// MAIN //

/**
* Reorders the real Schur factorization of a real matrix A = Q·T·Qᵀ, so that
* the diagonal block of T with row index IFST is moved to row ILST.
*
* The real Schur form T is reordered by an orthogonal similarity transformation
* Zᵀ · T · Z, and optionally the matrix Q of Schur vectors is updated by
* postmultiplication with Z.
*
* T must be in Schur canonical form (as output by DHSEQR), that is, block
* upper triangular with 1-by-1 and 2-by-2 diagonal blocks; each 2-by-2
* diagonal block has its diagonal elements equal and its off-diagonal elements
* of opposite sign.
*
* The body of `dtrexc` with IFST and ILST 1-based, as in the reference.
*
* @private
* @param {('none'|'update')} compq - `'update'` to update Q, `'none'` to not update Q
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} T - the upper quasi-triangular matrix
* @param {integer} strideT1 - stride of the first dimension of T
* @param {integer} strideT2 - stride of the second dimension of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {Float64Array} Q - orthogonal matrix (updated if compq=`'update'`)
* @param {integer} strideQ1 - stride of the first dimension of Q
* @param {integer} strideQ2 - stride of the second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Int32Array} ifst - input/output (length-1 array): row index of the block to move (1-based, as in the reference)
* @param {Int32Array} ilst - input/output (length-1 array): target row index (1-based, as in the reference)
* @param {Float64Array} WORK - workspace of length N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} status code (0 = success)
*/
function reorder( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst, WORK, strideWork, offsetWork ) {
	let nbnext, info, here, nbf, nbl;

	info = 0;
	const wantq = ( compq === 'update' );

	// Quick return
	if ( N <= 1 ) {
		return 0;
	}

	// 1-based i, j: oT + ( i * strideT1 ) + ( j * strideT2 )
	const oT = offsetT - strideT1 - strideT2;

	// Determine the first row of specified block and find out the size (NBF).
	if ( ifst[ 0 ] > 1 ) {
		if ( T[ oT + ( ( ifst[ 0 ] ) * strideT1 ) + ( ( ifst[ 0 ] - 1 ) * strideT2 ) ] !== 0.0 ) {
			ifst[ 0 ] -= 1;
		}
	}
	nbf = 1;
	if ( ifst[ 0 ] < N ) {
		if ( T[ oT + ( ( ifst[ 0 ] + 1 ) * strideT1 ) + ( ( ifst[ 0 ] ) * strideT2 ) ] !== 0.0 ) {
			nbf = 2;
		}
	}

	// Determine the first row of the final block and find out the size (NBL).
	if ( ilst[ 0 ] > 1 ) {
		if ( T[ oT + ( ( ilst[ 0 ] ) * strideT1 ) + ( ( ilst[ 0 ] - 1 ) * strideT2 ) ] !== 0.0 ) {
			ilst[ 0 ] -= 1;
		}
	}
	nbl = 1;
	if ( ilst[ 0 ] < N ) {
		if ( T[ oT + ( ( ilst[ 0 ] + 1 ) * strideT1 ) + ( ( ilst[ 0 ] ) * strideT2 ) ] !== 0.0 ) {
			nbl = 2;
		}
	}

	if ( ifst[ 0 ] === ilst[ 0 ] ) {
		return 0;
	}

	if ( ifst[ 0 ] < ilst[ 0 ] ) {
		// Move forward
		if ( nbf === 2 && nbl === 1 ) {
			ilst[ 0 ] -= 1;
		}
		if ( nbf === 1 && nbl === 2 ) {
			ilst[ 0 ] += 1;
		}

		here = ifst[ 0 ];

		while ( here < ilst[ 0 ] ) {
			// Swap block at HERE with next one
			if ( nbf === 1 || nbf === 2 ) {
				// Current block has NBF rows
				nbnext = 1;
				if ( here + nbf + 1 <= N ) {
					if ( T[ oT + ( ( here + nbf + 1 ) * strideT1 ) + ( ( here + nbf ) * strideT2 ) ] !== 0.0 ) {
						nbnext = 2;
					}
				}
				info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 1, nbf, nbnext, WORK, strideWork, offsetWork );
				if ( info !== 0 ) {
					ilst[ 0 ] = here;
					return info;
				}
				here += nbnext;

				// Check if 2-by-2 block broke up
				if ( nbf === 2 ) {
					if ( T[ oT + ( ( here + 1 ) * strideT1 ) + ( here * strideT2 ) ] === 0.0 ) {
						nbf = 3;
					}
				}
			} else {
				// Here we have NBF=3, meaning the original 2-by-2 block split into two 1-by-1
				nbnext = 1;
				if ( here + 3 <= N ) {
					if ( T[ oT + ( ( here + 3 ) * strideT1 ) + ( ( here + 2 ) * strideT2 ) ] !== 0.0 ) {
						nbnext = 2;
					}
				}
				info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here, 1, nbnext, WORK, strideWork, offsetWork );
				if ( info !== 0 ) {
					ilst[ 0 ] = here;
					return info;
				}
				if ( nbnext === 1 ) {
					// Swap single with single
					info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 1, 1, nbnext, WORK, strideWork, offsetWork );
					here += 1;
				} else {
					// Recheck if 2-by-2 block is still intact
					if ( T[ oT + ( ( here + 2 ) * strideT1 ) + ( ( here + 1 ) * strideT2 ) ] === 0.0 ) {
						nbnext = 1;
					}
					if ( nbnext === 2 ) {
						info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 1, 1, nbnext, WORK, strideWork, offsetWork );
						if ( info !== 0 ) {
							ilst[ 0 ] = here;
							return info;
						}
						here += 2;
					} else {
						info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 1, 1, 1, WORK, strideWork, offsetWork );
						info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here, 1, 1, WORK, strideWork, offsetWork );
						here += 2;
					}
				}
			}
		}
	} else {
		// Move backward
		here = ifst[ 0 ];

		while ( here > ilst[ 0 ] ) {
			if ( nbf === 1 || nbf === 2 ) {
				nbnext = 1;
				if ( here >= 3 ) {
					if ( T[ oT + ( ( here - 1 ) * strideT1 ) + ( ( here - 2 ) * strideT2 ) ] !== 0.0 ) {
						nbnext = 2;
					}
				}
				info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - nbnext - 1, nbnext, nbf, WORK, strideWork, offsetWork );
				if ( info !== 0 ) {
					ilst[ 0 ] = here;
					return info;
				}
				here -= nbnext;

				if ( nbf === 2 ) {
					if ( T[ oT + ( ( here + 1 ) * strideT1 ) + ( here * strideT2 ) ] === 0.0 ) {
						nbf = 3;
					}
				}
			} else {
				nbnext = 1;
				if ( here >= 3 ) {
					if ( T[ oT + ( ( here - 1 ) * strideT1 ) + ( ( here - 2 ) * strideT2 ) ] !== 0.0 ) {
						nbnext = 2;
					}
				}
				info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - nbnext - 1, nbnext, 1, WORK, strideWork, offsetWork );
				if ( info !== 0 ) {
					ilst[ 0 ] = here;
					return info;
				}
				if ( nbnext === 1 ) {
					info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 1, nbnext, 1, WORK, strideWork, offsetWork );
					here -= 1;
				} else {
					if ( T[ oT + ( here * strideT1 ) + ( ( here - 1 ) * strideT2 ) ] === 0.0 ) {
						nbnext = 1;
					}
					if ( nbnext === 2 ) {
						info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 2, 2, 1, WORK, strideWork, offsetWork );
						if ( info !== 0 ) {
							ilst[ 0 ] = here;
							return info;
						}
						here -= 2;
					} else {
						info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 1, 1, 1, WORK, strideWork, offsetWork );
						info = dlaexc( wantq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, here - 2, 1, 1, WORK, strideWork, offsetWork );
						here -= 2;
					}
				}
			}
		}
	}
	ilst[ 0 ] = here;

	return 0;
}

/**
* Reorders the real Schur factorization of a real matrix A = Q·T·Qᵀ, so that
* the diagonal block of T with row index IFST is moved to row ILST.
*
* The real Schur form T is reordered by an orthogonal similarity transformation
* Zᵀ · T · Z, and optionally the matrix Q of Schur vectors is updated by
* postmultiplication with Z.
*
* T must be in Schur canonical form (as output by DHSEQR), that is, block
* upper triangular with 1-by-1 and 2-by-2 diagonal blocks; each 2-by-2
* diagonal block has its diagonal elements equal and its off-diagonal elements
* of opposite sign.
*
* IFST and ILST are 0-based (CONVENTIONS S12). They may be adjusted on return
* when they point to the second row of a 2-by-2 block.
*
* @private
* @param {('none'|'update')} compq - `'update'` to update Q, `'none'` to not update Q
* @param {NonNegativeInteger} N - order of the matrix T
* @param {Float64Array} T - the upper quasi-triangular matrix
* @param {integer} strideT1 - stride of the first dimension of T
* @param {integer} strideT2 - stride of the second dimension of T
* @param {NonNegativeInteger} offsetT - starting index for T
* @param {Float64Array} Q - orthogonal matrix (updated if compq=`'update'`)
* @param {integer} strideQ1 - stride of the first dimension of Q
* @param {integer} strideQ2 - stride of the second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Int32Array} ifst - input/output (length-1 array): row index of the block to move (0-based)
* @param {Int32Array} ilst - input/output (length-1 array): target row index (0-based)
* @param {Float64Array} WORK - workspace of length N
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} status code (0 = success)
*/
function dtrexc( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst, WORK, strideWork, offsetWork ) {
	var info;
	ifst[ 0 ] += 1;
	ilst[ 0 ] += 1;
	info = reorder( compq, N, T, strideT1, strideT2, offsetT, Q, strideQ1, strideQ2, offsetQ, ifst, ilst, WORK, strideWork, offsetWork );
	ifst[ 0 ] -= 1;
	ilst[ 0 ] -= 1;
	return info;
}


// EXPORTS //

export default dtrexc;
