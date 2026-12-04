/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtprfs from './../lib/index.js';

// 3x3 upper triangular packed: A = [2 1 3; 0 4 5; 0 0 6]
const AP = new Float64Array( [ 2.0, 1.0, 4.0, 3.0, 5.0, 6.0 ] );

// b = A * [1, 2, 3] = [13, 23, 18]
const B = new Float64Array( [ 13.0, 23.0, 18.0 ] );
const X = new Float64Array( [ 1.0, 2.0, 3.0 ] );
const FERR = new Float64Array( 1 );
const BERR = new Float64Array( 1 );
const WORK = new Float64Array( 9 );
const IWORK = new Int32Array( 3 );

const info = dtprfs.strided( 'upper', 'no-transpose', 'non-unit', 3, 1, AP, 1, 0, B, 1, 3, 0, X, 1, 3, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( 'info:', info );   // eslint-disable-line no-console
console.log( 'FERR:', FERR );   // eslint-disable-line no-console
console.log( 'BERR:', BERR );   // eslint-disable-line no-console
