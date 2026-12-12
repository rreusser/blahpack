/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarrj from './../lib/index.js';

// Refine the eigenvalues of T = tridiag( 1, 2, 1 ), which are 2 - sqrt(2), 2, 2 + sqrt(2):
const N = 3;
const d = new Float64Array( [ 2.0, 2.0, 2.0 ] );
const E2 = new Float64Array( [ 1.0, 1.0 ] );
const PIVMIN = 2.2250738585072014e-308;
const SPDIAM = 4.0;
let w = new Float64Array( [ 0.6, 2.0, 3.4 ] );
let WERR = new Float64Array( [ 0.1, 0.1, 0.1 ] );
const WORK = new Float64Array( 2 * N );
const IWORK = new Int32Array( 2 * N );

// Using the standard interface:
let info = dlarrj( N, d, 1, E2, 1, 0, N - 1, 1.0e-14, 0, w, 1, WERR, 1, WORK, IWORK, PIVMIN, SPDIAM );
console.log( info, w, WERR ); // eslint-disable-line no-console

// Using the strided interface:
w = new Float64Array( [ 0.6, 2.0, 3.4 ] );
WERR = new Float64Array( [ 0.1, 0.1, 0.1 ] );
info = dlarrj.strided( N, d, 1, 0, E2, 1, 0, 0, N - 1, 1.0e-14, 0, w, 1, 0, WERR, 1, 0, WORK, 1, 0, IWORK, 1, 0, PIVMIN, SPDIAM );
console.log( info, w, WERR ); // eslint-disable-line no-console
