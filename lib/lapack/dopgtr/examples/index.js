/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dopgtr from './../lib/base.js';

// 3x3 symmetric matrix, upper packed after dsptrd:
const AP = new Float64Array( [ 5.3, -0.1, 1.7, -0.72, 3.16, 4.0 ] );
const TAU = new Float64Array( [ 0.0, 1.316 ] );
const Q = new Float64Array( 9 );
const WORK = new Float64Array( 3 );

const info = dopgtr( 'upper', 3, AP, 1, 0, TAU, 1, 0, Q, 1, 3, 0, WORK, 1, 0 );
console.log( 'info:', info );
console.log( 'Q:', Q );
