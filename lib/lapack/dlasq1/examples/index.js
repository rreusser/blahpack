/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq1 from './../lib/index.js';

// Compute the singular values of an upper bidiagonal matrix with diagonal `d` and superdiagonal `e`:
const N = 4;
let d = new Float64Array( [ 4.0, 3.0, 2.0, 1.0 ] );
let e = new Float64Array( [ 1.0, 0.5, 0.25 ] );
const WORK = new Float64Array( 4 * N );

// Using the standard interface:
let info = dlasq1( N, d, 1, e, 1, WORK );
console.log( info, d ); // eslint-disable-line no-console

// Using the strided interface:
d = new Float64Array( [ 4.0, 3.0, 2.0, 1.0 ] );
e = new Float64Array( [ 1.0, 0.5, 0.25 ] );
info = dlasq1.strided( N, d, 1, 0, e, 1, 0, WORK, 1, 0 );
console.log( info, d ); // eslint-disable-line no-console
