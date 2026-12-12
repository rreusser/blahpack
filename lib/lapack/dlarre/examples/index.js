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

import dlarre from './../lib/index.js';


// MAIN //

// The 1-2-1 matrix of order 5: d = [ 2, 2, 2, 2, 2 ], e = [ -1, -1, -1, -1 ]
const N = 5;
const d = new Float64Array( [ 2.0, 2.0, 2.0, 2.0, 2.0 ] );
const e = new Float64Array( [ -1.0, -1.0, -1.0, -1.0, 0.0 ] );
const E2 = new Float64Array( [ 1.0, 1.0, 1.0, 1.0, 0.0 ] );
const vl = new Float64Array( 1 );
const vu = new Float64Array( 1 );
const nsplit = new Int32Array( 1 );
const ISPLIT = new Int32Array( N );
const m = new Int32Array( 1 );
const w = new Float64Array( N );
const WERR = new Float64Array( N );
const WGAP = new Float64Array( N );
const IBLOCK = new Int32Array( N );
const INDEXW = new Int32Array( N );
const GERS = new Float64Array( 2 * N );
const pivmin = new Float64Array( 1 );

const eps = 2.220446049250313e-16;
const info = dlarre( 'all', N, vl, vu, 0, N - 1, d, 1, e, 1, E2, 1, Math.sqrt( eps ), 5.0e-3 * Math.sqrt( eps ), eps, nsplit, ISPLIT, 1, m, w, 1, WERR, 1, WGAP, 1, IBLOCK, 1, INDEXW, 1, GERS, 1, pivmin, null, null );

console.log( 'info = %d, blocks = %d, eigenvalues = %d', info, nsplit[ 0 ], m[ 0 ] ); // eslint-disable-line no-console

// The eigenvalues of L*D*L^T = T - sigma*I, where sigma is stored in e[ N-1 ]:
console.log( 'sigma = %d', e[ N - 1 ] ); // eslint-disable-line no-console
console.log( w ); // eslint-disable-line no-console
