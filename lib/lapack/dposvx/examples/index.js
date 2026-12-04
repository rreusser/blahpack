/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dposvx from './../lib/index.js';

const N = 3;
const nrhs = 1;

// Symmetric positive definite matrix (column-major, upper triangle used):
const A = new Float64Array( [ 4.0, 2.0, 0.0, 2.0, 5.0, 1.0, 0.0, 1.0, 3.0 ] );
const AF = new Float64Array( N * N );
const B = new Float64Array( [ 6.0, 8.0, 4.0 ] );
const X = new Float64Array( N * nrhs );
const s = new Float64Array( N );
const rcond = new Float64Array( 1 );
const FERR = new Float64Array( nrhs );
const BERR = new Float64Array( nrhs );

// Using the standard interface:
const equed = [ 'none' ];
const info = dposvx( 'column-major', 'not-factored', 'upper', N, nrhs, A, N, AF, N, equed, s, 1, B, N, X, N, rcond, FERR, 1, BERR, 1, null, null );
console.log( info );
// => 0

console.log( equed[ 0 ] );
// => 'none'

console.log( rcond[ 0 ] );
// => ~0.25

console.log( X );
// => <Float64Array>[ 1.0, 1.0, 1.0 ]
