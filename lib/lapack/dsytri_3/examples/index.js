/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytri3 from './../lib/index.js';

// Trivial 1x1 example: factored form of [[5]] equals itself; its inverse is [[0.2]].
const A = new Float64Array( [ 5.0 ] );
const e = new Float64Array( [ 0.0 ] );
const ipiv = new Int32Array( [ 0 ] );
const work = new Float64Array( 12 );

const info = dsytri3.strided( 'lower', 1, A, 1, 1, 0, e, 1, 0, ipiv, 1, 0, work, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( A ); // eslint-disable-line no-console
