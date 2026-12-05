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
import zgeequ from './../lib/index.js';

// Compute row and column scalings to equilibrate a badly scaled 3x3 complex matrix (column-major):
const M = 3;
const N = 3;
const A = new Complex128Array( [ 1.0, 1.0, 1000.0, 0.0, 0.001, 0.0, 2.0, 0.0, 3000.0, 1000.0, 0.002, 0.0, 3.0, -1.0, 1000.0, 0.0, 0.005, 0.001 ] );
const r = new Float64Array( M );
const c = new Float64Array( N );
const rowcnd = new Float64Array( 1 );
const colcnd = new Float64Array( 1 );
const amax = new Float64Array( 1 );

// Using the standard interface:
let info = zgeequ( 'column-major', M, N, A, M, r, 1, c, 1, rowcnd, colcnd, amax );
console.log( info, r, c, rowcnd[ 0 ], colcnd[ 0 ], amax[ 0 ] ); // eslint-disable-line no-console

// Using the strided interface:
info = zgeequ.strided( M, N, A, 1, M, 0, r, 1, 0, c, 1, 0, rowcnd, colcnd, amax );
console.log( info, r, c, rowcnd[ 0 ], colcnd[ 0 ], amax[ 0 ] ); // eslint-disable-line no-console
