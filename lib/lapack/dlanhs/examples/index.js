/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlanhs from './../lib/index.js';


// 3x3 upper Hessenberg matrix (column-major, LDA=3):

// A = [ 1  2  3 ]

//     [ 4  5  6 ]

//     [ 0  7  8 ]
const A = new Float64Array([
	1.0,
	4.0,
	0.0,
	2.0,
	5.0,
	7.0,
	3.0,
	6.0,
	8.0
]);
const WORK = new Float64Array( 3 );

// Max norm: largest absolute value
const maxNorm = dlanhs( 'column-major', 'max', 3, A, 3, WORK );
console.log( 'Max norm: %d', maxNorm ); // eslint-disable-line no-console
// => Max norm: 8

// One norm: maximum column sum
const oneNorm = dlanhs( 'column-major', 'one-norm', 3, A, 3, WORK );
console.log( 'One norm: %d', oneNorm ); // eslint-disable-line no-console
// => One norm: 17

// Infinity norm: maximum row sum
const infNorm = dlanhs( 'column-major', 'inf-norm', 3, A, 3, WORK );
console.log( 'Infinity norm: %d', infNorm ); // eslint-disable-line no-console
// => Infinity norm: 15

// Frobenius norm: sqrt of sum of squares
const frobNorm = dlanhs( 'column-major', 'frobenius', 3, A, 3, WORK );
console.log( 'Frobenius norm: %d', frobNorm ); // eslint-disable-line no-console
// => Frobenius norm: 14.2828568570857
