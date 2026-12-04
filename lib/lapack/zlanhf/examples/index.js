/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-console */

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zlanhf from './../lib/index.js';

// 3x3 Hermitian matrix in RFP (TRANSR='N', UPLO='U'):
const A = new Complex128Array([
	5.0,
	-1.0,
	0.0,
	6.0,
	9.0,
	0.0,
	1.0,
	0.0,
	2.0,
	3.0,
	4.0,
	0.0
]);
const WORK = new Float64Array( 3 );

let result = zlanhf( 'max', 'no-transpose', 'upper', 3, A, 1, WORK );
console.log( 'Max norm: ' + result );

result = zlanhf( 'one-norm', 'no-transpose', 'upper', 3, A, 1, WORK );
console.log( 'One norm: ' + result );

result = zlanhf( 'frobenius', 'no-transpose', 'upper', 3, A, 1, WORK );
console.log( 'Frobenius norm: ' + result );
