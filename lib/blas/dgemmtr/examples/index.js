/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgemmtr from './../lib/index.js';

// Update only the upper triangle of C := alpha*A*B + beta*C (2-by-2, column-major); C(2,1) holds a sentinel that stays untouched:
const A = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
const B = new Float64Array( [ 5.0, 6.0, 7.0, 8.0 ] );
const C = new Float64Array( [ 0.0, 99.0, 0.0, 0.0 ] );

dgemmtr( 'column-major', 'upper', 'no-transpose', 'no-transpose', 2, 2, 1.0, A, 2, B, 2, 0.0, C, 2 );
console.log( C ); // eslint-disable-line no-console
// => Float64Array [ 23, 99, 31, 46 ]
