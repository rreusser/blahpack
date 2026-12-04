/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpptrs from './../lib/index.js';

// Factored upper Cholesky of A = [4 2 1; 2 5 3; 1 3 9]:
const AP = new Float64Array( [ 2.0, 1.0, 2.0, 0.5, 1.25, 2.68095132369090194 ] );
const B = new Float64Array( [ 1.0, 2.0, 3.0 ] );

const info = dpptrs.strided( 'upper', 3, 1, AP, 1, 0, B, 1, 3, 0 );
console.log( 'info:', info );
console.log( 'x:', B );
