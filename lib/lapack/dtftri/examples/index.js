/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtftri from './../lib/index.js';

// 3x3 lower triangular matrix in RFP format (TRANSR='N', UPLO='L'):
const A = new Float64Array([
	4.0,
	1.0,
	1.5,
	9.0,
	7.0,
	2.5
]);

const info = dtftri( 'no-transpose', 'lower', 'non-unit', 3, A, 1 );

console.log( 'info:', info ); // eslint-disable-line no-console
