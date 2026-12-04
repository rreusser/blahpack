/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dspsv from './../lib/index.js';

/*
* Solve a 3x3 symmetric system A*x = b using upper packed storage:
* A = [ 4  2  1; 2  5  3; 1  3  6 ]
* Upper packed: [ 4, 2, 5, 1, 3, 6 ]
* b = A * [1,1,1]^T = [7, 10, 10]
*/

const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
const IPIV = new Int32Array( 3 );
const B = new Float64Array( [ 7.0, 10.0, 10.0 ] );

const info = dspsv( 'column-major', 'upper', 3, 1, AP, IPIV, 1, B, 3 );

console.log( 'info:', info );
console.log( 'Solution x:', B );
// => x = [1, 1, 1]
