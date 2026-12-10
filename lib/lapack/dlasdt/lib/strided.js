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

import { format } from '../../../util.js';
import base from './base.js';


// MAIN //

/**
* Create a tree of subproblems for bidiagonal divide and conquer.
*
* @param {NonNegativeInteger} N - number of columns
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
* @param {integer} msub - on entry, the maximum row dimension each subproblem at the bottom of the tree can be of.
* @returns {Int32Array} `NDIMR`
*/
function dlasdt( N, lvl, nd, INODE, strideINODE, offsetINODE, NDIML, strideNDIML, offsetNDIML, NDIMR, strideNDIMR, offsetNDIMR, msub ) { // eslint-disable-line max-len, max-params
	if ( N < 0 ) {
		throw new RangeError( format( 'invalid argument. First argument must be a nonnegative integer. Value: `%d`.', N ) );
	}
	return base( N, lvl, nd, INODE, strideINODE, offsetINODE, NDIML, strideNDIML, offsetNDIML, NDIMR, strideNDIMR, offsetNDIMR, msub ); // eslint-disable-line max-len
}


// EXPORTS //

export default dlasdt;
