/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsyconvf from './../lib/index.js';

const N = 3;
const A = new Float64Array( [ 1.0, 0.0, 0.0, 2.0, 5.0, 0.0, 3.0, 6.0, 9.0 ] );
const E = new Float64Array( N );
const IPIV = new Int32Array( [ 0, 1, 2 ] );

dsyconvf( 'column-major', 'upper', 'convert', N, A, N, E, 1, IPIV, 1 );

console.log( A ); // eslint-disable-line no-console
console.log( E ); // eslint-disable-line no-console
