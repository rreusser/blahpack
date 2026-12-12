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

import dlarrv from './../lib/index.js';

// Root representation T - sigma*I = L*D*L^T of the 2-by-2 matrix T = [ 2, 0.75; 0.75, -1 ], as dlarre computes it (the shift sigma = 2.1770509853959585 is stored in the last element of `l`):
const N = 2;
const d = new Float64Array( [ -0.1770509853959585, -4.302464340355524e-8 ] );
const l = new Float64Array( [ -4.236067923161752, 2.1770509853959585 ] );

// Eigenvalue approximations relative to the shift, their error bounds and gaps:
const w = new Float64Array( [ -3.354101968520798, -2.271116257765002e-9 ] );
const WERR = new Float64Array( [ 2.0649138601587267e-15, 1.3981863052180766e-24 ] );
const WGAP = new Float64Array( [ 3.3541019662496794, 0.5729490168751578 ] );

// One block (ending at row 1, 0-based), both eigenvalues in it:
const ISPLIT = new Int32Array( [ 1 ] );
const IBLOCK = new Int32Array( [ 0, 0 ] );
const INDEXW = new Int32Array( [ 0, 1 ] );

// Gershgorin intervals of T:
const GERS = new Float64Array( [ 1.25, 2.75, -1.75, -0.25 ] );

const Z = new Float64Array( N * N );
const ISUPPZ = new Int32Array( 2 * N );

const info = dlarrv( 'column-major', N, -1.75, 2.75, d, 1, l, 1, 2.2250738585072014e-308, ISPLIT, 1, N, 0, N - 1, 1.0e-3, 1.4901161193847656e-8, 7.450580596923828e-11, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, GERS, 1, Z, N, ISUPPZ, 1, null, null ); // eslint-disable-line max-len
console.log( info ); // eslint-disable-line no-console
// => 0
console.log( w ); // eslint-disable-line no-console
// => <Float64Array>[ ~-1.177, ~2.177 ]
console.log( Z ); // eslint-disable-line no-console
// => <Float64Array>[ ~-0.230, ~0.973, ~0.973, ~0.230 ]
