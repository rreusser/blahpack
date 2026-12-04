/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlange from './../lib/index.js';


// 3x4 column-major matrix:

// A = [  1.0  -4.0   7.0  -2.0 ]

//     [ -3.0   5.0  -8.0   6.0 ]

//     [  2.0  -1.0   9.0  -3.0 ]
const A = new Float64Array([
	1.0,
	-3.0,
	2.0,
	-4.0,
	5.0,
	-1.0,
	7.0,
	-8.0,
	9.0,
	-2.0,
	6.0,
	-3.0
]);
const WORK = new Float64Array( 3 );

// Max norm: largest absolute value
const maxNorm = dlange( 'column-major', 'max', 3, 4, A, 3, WORK );
console.log( 'Max norm: %d', maxNorm ); // eslint-disable-line no-console
// => Max norm: 9

// One norm: maximum column sum
const oneNorm = dlange( 'column-major', 'one-norm', 3, 4, A, 3, WORK );
console.log( 'One norm: %d', oneNorm ); // eslint-disable-line no-console
// => One norm: 24

// Infinity norm: maximum row sum
const infNorm = dlange( 'column-major', 'inf-norm', 3, 4, A, 3, WORK );
console.log( 'Infinity norm: %d', infNorm ); // eslint-disable-line no-console
// => Infinity norm: 22

// Frobenius norm: sqrt of sum of squares
const frobNorm = dlange( 'column-major', 'frobenius', 3, 4, A, 3, WORK );
console.log( 'Frobenius norm: %d', frobNorm ); // eslint-disable-line no-console
// => Frobenius norm: 17.291616465790582
