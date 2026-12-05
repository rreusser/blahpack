/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlag2s from './../lib/index.js';

const M = 3;
const N = 3;
const A = new Float64Array( [ 1.1, 2.2, 3.3, 4.4, 5.5, 6.6, 7.7, 8.8, 9.9 ] );
const SA = new Float32Array( M * N );

const info = dlag2s( 'column-major', M, N, A, M, SA, M );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( SA ); // eslint-disable-line no-console
