/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqz1 from './../lib/index.js';

// Column-major 3x3 matrices A and B:
const A = new Float64Array( [ 4.0, 2.0, 0.0, 1.0, 5.0, 3.0, 0.5, 1.0, 6.0 ] );
const B = new Float64Array( [ 2.0, 0.0, 0.0, 0.5, 3.0, 0.0, 0.1, 0.5, 4.0 ] );
let v = new Float64Array( 3 );

// Standard interface:
dlaqz1( 'column-major', A, 3, B, 3, 1.0, 2.0, 0.0, 1.0, 1.0, v, 1 );
console.log( v );

// strided interface:
v = new Float64Array( 3 );
dlaqz1.strided( A, 1, 3, 0, B, 1, 3, 0, 1.0, 2.0, 0.0, 1.0, 1.0, v, 1, 0 );
console.log( v );
