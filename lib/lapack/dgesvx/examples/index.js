/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesvx from './../lib/index.js';

const N = 3;
const nrhs = 1;

// Column-major 3x3 matrix and right-hand side (solution is [ 1, 1, 1 ]):
const A = new Float64Array( [ 4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 2.0 ] );
const AF = new Float64Array( N * N );
const IPIV = new Int32Array( N );
const r = new Float64Array( N );
const c = new Float64Array( N );
const B = new Float64Array( [ 5.0, 5.0, 3.0 ] );
const X = new Float64Array( N * nrhs );
const rcond = new Float64Array( 1 );
const FERR = new Float64Array( nrhs );
const BERR = new Float64Array( nrhs );
const WORK = new Float64Array( 4 * N );
const IWORK = new Int32Array( N );
const equed = [ 'none' ];

// Using the standard interface:
let info = dgesvx( 'column-major', 'not-factored', 'no-transpose', N, nrhs, A, N, AF, N, IPIV, 1, equed, r, 1, c, 1, B, N, X, N, rcond, FERR, 1, BERR, 1, WORK, IWORK );
console.log( info );
// => 0

console.log( X );
// => <Float64Array>[ ~1.0, ~1.0, ~1.0 ]

console.log( equed[ 0 ], rcond[ 0 ], WORK[ 0 ] ); // equilibration, reciprocal condition number, reciprocal pivot growth

// Using the strided interface:
equed[ 0 ] = 'none';
info = dgesvx.strided( 'not-factored', 'no-transpose', N, nrhs, A, 1, N, 0, AF, 1, N, 0, IPIV, 1, 0, equed, r, 1, 0, c, 1, 0, B, 1, N, 0, X, 1, N, 0, rcond, FERR, 1, 0, BERR, 1, 0, WORK, 1, 0, IWORK, 1, 0 );
console.log( info );
// => 0

console.log( X );
// => <Float64Array>[ ~1.0, ~1.0, ~1.0 ]
