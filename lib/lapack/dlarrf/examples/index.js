/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarrf from './../lib/index.js';

// Build a simple 4x4 well-separated symmetric tridiagonal cluster (LDL^T form):
const N = 4;
const d = new Float64Array( [ 4.0, 3.0, 2.0, 1.0 ] );
const l = new Float64Array( [ 0.1, 0.1, 0.1, 0.0 ] );
const ld = new Float64Array( [ 0.4, 0.3, 0.2, 0.0 ] );
const w = new Float64Array( [ 0.95, 1.95, 2.95, 4.05 ] );
const wgap = new Float64Array( [ 0.9, 0.9, 1.0, 0.0 ] );
const werr = new Float64Array( [ 1e-3, 1e-3, 1e-3, 1e-3 ] );

// Allocate outputs (sigma is length 1, dplus/lplus hold the new RRR):
const sigma = new Float64Array( 1 );
const dplus = new Float64Array( N );
const lplus = new Float64Array( N );
const work = new Float64Array( 2 * N );

// eslint-disable-next-line max-len
const info = dlarrf( N, d, 1, l, 1, ld, 1, 1, 4, w, 1, wgap, 1, werr, 1, 4.0, 1.0, 1.0, 2.2250738585072014e-308, sigma, dplus, 1, lplus, 1, work );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( 'sigma: ' + sigma[ 0 ] ); // eslint-disable-line no-console
console.log( 'dplus: ' + dplus ); // eslint-disable-line no-console
console.log( 'lplus: ' + lplus ); // eslint-disable-line no-console
