/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtplqt2 from './../lib/index.js';

// Lower triangular M-by-M matrix A (column-major)
const A = new Float64Array( [ 2.0, 0.5, 0.25, 0.0, 3.0, 0.75, 0.0, 0.0, 4.0 ] );

// Pentagonal M-by-N matrix B with l=2 lower-trapezoidal columns
const B = new Float64Array( [ 0.9, 0.2, 0.6, 0.0, 1.3, 0.4, 0.0, 0.0, 1.1 ] );

const T = new Float64Array( 9 );

const info = dtplqt2( 'column-major', 3, 3, 2, A, 3, B, 3, T, 3 );
console.log( 'info: ' + info ); // eslint-disable-line no-console
console.log( T ); // eslint-disable-line no-console
