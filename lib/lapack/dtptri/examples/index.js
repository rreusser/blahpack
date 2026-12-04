/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtptri from './../lib/index.js';

// 3x3 upper triangular packed: A = [2 1 3; 0 4 5; 0 0 6]
const AP = new Float64Array( [ 2.0, 1.0, 4.0, 3.0, 5.0, 6.0 ] );

const info = dtptri( 'column-major', 'upper', 'non-unit', 3, AP );
console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'inverse (packed):', AP ); // eslint-disable-line no-console
