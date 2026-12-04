/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrsRook from './../lib/index.js';

// Solve a 1x1 system: 4*x = 8
const A = new Float64Array( [ 4.0 ] );
const ipiv = new Int32Array( [ 0 ] );
const b = new Float64Array( [ 8.0 ] );

dsytrsRook( 'column-major', 'lower', 1, 1, A, 1, ipiv, 1, b, 1 );
console.log( b ); // eslint-disable-line no-console
