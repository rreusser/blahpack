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
import zsytriRook from './../lib/index.js';

// 1x1 complex symmetric factorization (already factored): A = [4 + i].
const A = new Complex128Array( [ 4.0, 1.0 ] );
const IPIV = new Int32Array( [ 0 ] );
const WORK = new Complex128Array( 1 );

const info = zsytriRook( 'column-major', 'upper', 1, A, 1, IPIV, 1, WORK );

console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'A (inverse):', A ); // eslint-disable-line no-console
