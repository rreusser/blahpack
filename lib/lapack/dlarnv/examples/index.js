/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarnv from './../lib/index.js';

const N = 5;
const iseed = new Int32Array( [ 1, 2, 3, 5 ] ); // ISEED(4) must be odd
const x = new Float64Array( N );

// Using the standard interface (uniform (0,1) distribution):
dlarnv( 1, iseed, 1, N, x, 1 );
console.log( x ); // eslint-disable-line no-console

// Using the strided interface (normal (0,1) distribution):
dlarnv.strided( 3, iseed, 1, 0, N, x, 1, 0 );
console.log( x ); // eslint-disable-line no-console
