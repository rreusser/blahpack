/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dopmtr from './../lib/index.js';

// AP and TAU from dsptrd('upper', 4, ...) on a symmetric packed matrix:
const AP = new Float64Array( [ 2.26, -0.09, 1.18, -0.58, 0.90, 5.56, -0.4, -0.2, 3.0, -1.0 ] ); // eslint-disable-line max-len
const TAU = new Float64Array( [ 0.0, 1.50, 1.67 ] );

// Apply Q to 4x4 identity from the left:
const C = new Float64Array( [ 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1 ] ); // eslint-disable-line max-len
const WORK = new Float64Array( 4 );

dopmtr.strided( 'left', 'upper', 'no-transpose', 4, 4, AP, 1, 0, TAU, 1, 0, C, 1, 4, 0, WORK, 1, 0 ); // eslint-disable-line max-len

console.log( 'Q (columns of C):' );
console.log( C );
