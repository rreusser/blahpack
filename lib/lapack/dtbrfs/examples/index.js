/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtbrfs from './../lib/index.js';

// 4x4 upper triangular band (kd=2), band storage (col-major, ldab=3):
const AB = new Float64Array([
	0,
	0,
	2,
	0,
	1,
	4,
	3,
	5,
	6,
	2,
	1,
	3
]);

// B = A * [1, 2, 3, 4] = [13, 31, 22, 12]:
const B = new Float64Array( [ 13.0, 31.0, 22.0, 12.0 ] );
const X = new Float64Array( [ 1.0, 2.0, 3.0, 4.0 ] );
const FERR = new Float64Array( 1 );
const BERR = new Float64Array( 1 );
const WORK = new Float64Array( 12 );
const IWORK = new Int32Array( 4 );

const info = dtbrfs.strided( 'upper', 'no-transpose', 'non-unit', 4, 2, 1, AB, 1, 3, 0, B, 1, 4, 0, X, 1, 4, 0, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 ); // eslint-disable-line max-len
console.log( 'info:', info );   // eslint-disable-line no-console
console.log( 'FERR:', FERR );   // eslint-disable-line no-console
console.log( 'BERR:', BERR );   // eslint-disable-line no-console
