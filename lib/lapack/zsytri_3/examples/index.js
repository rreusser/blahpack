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
import zsytri3 from './../lib/index.js';

// Trivial 1x1 complex-symmetric example: factored form of [[5+2i]] equals itself; its inverse is [[1/(5+2i)]] = [[5/29, -2/29]].
const A = new Complex128Array( [ 5.0, 2.0 ] );
const e = new Complex128Array( [ 0.0, 0.0 ] );
const ipiv = new Int32Array( [ 0 ] );
const work = new Complex128Array( 12 );

const info = zsytri3.strided( 'lower', 1, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( new Float64Array( A.buffer ) ); // eslint-disable-line no-console
