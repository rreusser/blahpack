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
import zsytri3x from './../lib/index.js';

// Trivial 1x1 example: the factored form of [[4+1i]] is itself.
const A = new Complex128Array( [ 4.0, 1.0 ] );
const e = new Complex128Array( 1 );
const ipiv = new Int32Array( [ 0 ] );
// WORK is (N+nb+1)-by-(nb+3): 12 elements for N = nb = 1.
const work = new Complex128Array( 12 );

const info = zsytri3x( 'column-major', 'lower', 1, A, 1, e, 1, ipiv, 1, work, 1 );
console.log( info ); // eslint-disable-line no-console
console.log( A.get( 0 ) ); // eslint-disable-line no-console
