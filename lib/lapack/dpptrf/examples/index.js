/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpptrf from './../lib/index.js';

// 3x3 SPD matrix in upper packed format:
const AP = new Float64Array( [ 25.0, 5.0, 10.0, -5.0, 2.0, 6.0 ] );

const info = dpptrf( 'column-major', 'upper', 3, AP );

console.log( 'info: %d', info );
console.log( 'U (packed):', AP );
