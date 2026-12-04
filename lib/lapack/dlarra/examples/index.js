/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarra from './../lib/index.js';

// Symmetric tridiagonal matrix with a negligible off-diagonal entry:
var N = 4;
var d = new Float64Array( [ 4.0, 3.0, 2.0, 1.0 ] );
var e = new Float64Array( [ 1.0, 1.0e-20, 0.5, 0.0 ] );
var E2 = new Float64Array( [ 1.0, 1.0e-40, 0.25, 0.0 ] );
var nsplit = new Int32Array( 1 );
var ISPLIT = new Int32Array( N );

// Using the standard interface (absolute splitting criterion):
var info = dlarra( N, d, 1, e, 1, E2, 1, -1.0e-10, 5.0, nsplit, ISPLIT, 1 );
console.log( info, nsplit, ISPLIT ); // eslint-disable-line no-console

// Using the strided interface:
info = dlarra.strided( N, d, 1, 0, e, 1, 0, E2, 1, 0, -1.0e-10, 5.0, nsplit, ISPLIT, 1, 0 );
console.log( info, nsplit, ISPLIT ); // eslint-disable-line no-console
