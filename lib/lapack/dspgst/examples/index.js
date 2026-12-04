/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpptrf from './../../dpptrf/lib/index.js';
import dspgst from './../lib/index.js';


// 3x3 SPD matrix B in upper packed format: [4 2 1; 2 5 1; 1 1 3]
const BP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 1.0, 3.0 ] );
dpptrf( 'column-major', 'upper', 3, BP );

// 3x3 symmetric matrix A in upper packed format: [4 2 1; 2 5 3; 1 3 6]
const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );

// Compute inv(U^T)*A*inv(U):
const info = dspgst( 'column-major', 1, 'upper', 3, AP, BP );

console.log( 'info: %d', info ); // eslint-disable-line no-console
console.log( 'AP (packed):', AP ); // eslint-disable-line no-console
