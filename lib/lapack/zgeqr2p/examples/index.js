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
import zgeqr2p from './../lib/index.js';

const M = 3;
const N = 2;

// Column-major 3x2 complex matrix
const A = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0, 3.0, 0.0, 4.0, 1.0, 5.0, 1.0, 6.0, 1.0 ] ); // eslint-disable-line max-len
const TAU = new Complex128Array( 2 );
const WORK = new Complex128Array( 2 );

zgeqr2p( 'column-major', M, N, A, M, TAU, 1, WORK );

console.log( A ); // eslint-disable-line no-console
console.log( TAU ); // eslint-disable-line no-console
