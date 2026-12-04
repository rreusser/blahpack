/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetc2 from './../lib/index.js';

const N = 3;

// Column-major, nonsingular 3-by-3 matrix:
const A0 = [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 6.0 ];

// Using the standard interface:
let A = new Float64Array( A0 );
let IPIV = new Int32Array( N );
let JPIV = new Int32Array( N );
let out = dgetc2( 'column-major', N, A, N, IPIV, 1, JPIV, 1 );
console.log( out, A, IPIV, JPIV ); // eslint-disable-line no-console

// Using the strided interface:
A = new Float64Array( A0 );
IPIV = new Int32Array( N );
JPIV = new Int32Array( N );
out = dgetc2.strided( N, A, 1, N, 0, IPIV, 1, 0, JPIV, 1, 0 );
console.log( out, A, IPIV, JPIV ); // eslint-disable-line no-console
