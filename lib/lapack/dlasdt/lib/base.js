/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len */

// MODULES //

import { log } from '../../../util.js';


// VARIABLES //

const LOG2 = log( 2.0 );


// MAIN //

/**
* Creates a tree of subproblems for bidiagonal divide and conquer.
*
* ## Notes
*
* -   `INODE` holds 0-based positions (CONVENTIONS S12); the reference's are 1-based. `NDIML` and `NDIMR` hold sizes.
*
* @private
* @param {NonNegativeInteger} N - number of diagonal elements of the bidiagonal matrix
* @param {Int32Array} lvl - single-element array; on exit, the number of levels on the computation tree
* @param {Int32Array} nd - single-element array; on exit, the number of nodes on the tree
* @param {Int32Array} INODE - output: 0-based centers of the subproblems (the reference's are 1-based)
* @param {integer} strideINODE - stride length for `INODE`
* @param {NonNegativeInteger} offsetINODE - starting index for `INODE`
* @param {Int32Array} NDIML - output: row dimensions of the left children (sizes, not indices)
* @param {integer} strideNDIML - stride length for `NDIML`
* @param {NonNegativeInteger} offsetNDIML - starting index for `NDIML`
* @param {Int32Array} NDIMR - output: row dimensions of the right children (sizes, not indices)
* @param {integer} strideNDIMR - stride length for `NDIMR`
* @param {NonNegativeInteger} offsetNDIMR - starting index for `NDIMR`
* @param {integer} msub - maximum row dimension each subproblem at the bottom of the tree can be of
* @returns {Int32Array}
*/
function dlasdt( N, lvl, nd, INODE, strideINODE, offsetINODE, NDIML, strideNDIML, offsetNDIML, NDIMR, strideNDIMR, offsetNDIMR, msub ) { // eslint-disable-line max-len, max-params
	let ncrnt, llst, nlvl, il, ir, i;

	// Find the number of levels on the tree...
	const maxn = ( N > 1 ) ? N : 1;
	const temp = log( maxn / ( msub + 1 ) ) / LOG2;
	lvl[ 0 ] = ( temp | 0 ) + 1;

	i = ( N / 2 ) | 0;
	INODE[ offsetINODE ] = i;
	NDIML[ offsetNDIML ] = i;
	NDIMR[ offsetNDIMR ] = N - i - 1;
	il = -1;
	ir = 0;
	llst = 1;

	for ( nlvl = 1; nlvl <= lvl[ 0 ] - 1; nlvl += 1 ) {
		// Constructing the tree at (nlvl+1)-st level. The number of
		// Nodes created on this level is llst * 2.
		for ( i = 0; i <= llst - 1; i += 1 ) {
			il += 2;
			ir += 2;
			ncrnt = llst + i - 1;

			// Left child (il):
			NDIML[ offsetNDIML + ( il * strideNDIML ) ] = ( NDIML[ offsetNDIML + ( ncrnt * strideNDIML ) ] / 2 ) | 0;
			NDIMR[ offsetNDIMR + ( il * strideNDIMR ) ] = NDIML[ offsetNDIML + ( ncrnt * strideNDIML ) ] - NDIML[ offsetNDIML + ( il * strideNDIML ) ] - 1;
			INODE[ offsetINODE + ( il * strideINODE ) ] = INODE[ offsetINODE + ( ncrnt * strideINODE ) ] - NDIMR[ offsetNDIMR + ( il * strideNDIMR ) ] - 1;

			// Right child (ir):
			NDIML[ offsetNDIML + ( ir * strideNDIML ) ] = ( NDIMR[ offsetNDIMR + ( ncrnt * strideNDIMR ) ] / 2 ) | 0;
			NDIMR[ offsetNDIMR + ( ir * strideNDIMR ) ] = NDIMR[ offsetNDIMR + ( ncrnt * strideNDIMR ) ] - NDIML[ offsetNDIML + ( ir * strideNDIML ) ] - 1;
			INODE[ offsetINODE + ( ir * strideINODE ) ] = INODE[ offsetINODE + ( ncrnt * strideINODE ) ] + NDIML[ offsetNDIML + ( ir * strideNDIML ) ] + 1;
		}
		llst *= 2;
	}
	nd[ 0 ] = ( llst * 2 ) - 1;
	return NDIMR;
}


// EXPORTS //

export default dlasdt;
