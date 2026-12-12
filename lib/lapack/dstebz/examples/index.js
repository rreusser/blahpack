/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dstebz from './../lib/index.js';

// Symmetric tridiagonal matrix with diagonal `d` and off-diagonal `e`:
const N = 4;
const d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0 ] );
const e = new Float64Array( [ -1.0, -1.0, -1.0 ] );
const M = new Int32Array( 1 );
const nsplit = new Int32Array( 1 );
const w = new Float64Array( N );
const IBLOCK = new Int32Array( N );
const ISPLIT = new Int32Array( N );
const WORK = new Float64Array( 4 * N );
const IWORK = new Int32Array( 3 * N );

// Using the standard interface:
let info = dstebz( 'all', 'entire', N, 0.0, 0.0, 0, N - 1, 0.0, d, 1, e, 1, M, nsplit, w, 1, IBLOCK, 1, ISPLIT, 1, WORK, IWORK );
// IBLOCK: 0-based block number of each eigenvalue; ISPLIT: 0-based last row of each block
console.log( info, M[ 0 ], w, IBLOCK, ISPLIT.subarray( 0, nsplit[ 0 ] ) );

// Using the strided interface:
info = dstebz.strided( 'all', 'entire', N, 0.0, 0.0, 0, N - 1, 0.0, d, 1, 0, e, 1, 0, M, nsplit, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info, M[ 0 ], w );
