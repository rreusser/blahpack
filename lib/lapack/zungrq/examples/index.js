/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zungrq from './../lib/index.js';

const M = 3;
const N = 4;
const K = M;
const A = new Complex128Array( M * N );
const TAU = new Complex128Array( K );
const WORK = new Complex128Array( M * 32 );

// Using the standard interface (column-major):
let out = zungrq( 'column-major', M, N, K, A, M, TAU, 1, WORK );
console.log( out ); // eslint-disable-line no-console

// Using the strided interface:
out = zungrq.strided( M, N, K, A, 1, M, 0, TAU, 1, 0, WORK, 1, 0 );
console.log( out ); // eslint-disable-line no-console
