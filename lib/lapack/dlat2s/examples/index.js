/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlat2s from './../lib/index.js';

const N = 3;
const A = new Float64Array( [ 1.1, 2.2, 3.3, 4.4, 5.5, 6.6, 7.7, 8.8, 9.9 ] );
const SA = new Float32Array( N * N );

const info = dlat2s( 'column-major', 'upper', N, A, N, SA, N );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( SA ); // eslint-disable-line no-console
