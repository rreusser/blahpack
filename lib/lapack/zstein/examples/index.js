/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zstein from './../lib/index.js';

// Symmetric tridiagonal matrix with diagonal `d` and subdiagonal `e`:
const N = 4;
const d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0 ] );
const e = new Float64Array( [ -1.0, -1.0, -1.0 ] );

// Eigenvalues (e.g., as computed by dstebz with order 'block'), all in a single block:
const M = 4;
const w = new Float64Array( [ 0.38196601125010476, 1.381966011250105, 2.6180339887498945, 3.6180339887498945 ] );
const IBLOCK = new Int32Array( [ 0, 0, 0, 0 ] ); // 0-based block number of each eigenvalue
const ISPLIT = new Int32Array( [ 3, 0, 0, 0 ] ); // 0-based last row of each block
const WORK = new Float64Array( 5 * N );
const IWORK = new Int32Array( N );
const IFAIL = new Int32Array( M );
let Z = new Complex128Array( N * M );

// Using the standard interface:
let info = zstein( 'column-major', N, d, 1, e, 1, M, w, 1, IBLOCK, 1, ISPLIT, 1, Z, N, WORK, IWORK, IFAIL, 1 );
console.log( info, Z );

// Using the strided interface:
Z = new Complex128Array( N * M );
info = zstein.strided( N, d, 1, 0, e, 1, 0, M, w, 1, 0, IBLOCK, 1, 0, ISPLIT, 1, 0, Z, 1, N, 0, WORK, 1, 0, IWORK, 1, 0, IFAIL, 1, 0 );
console.log( info, Z );
