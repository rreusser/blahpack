/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsytrf from './../../dsytrf/lib/index.js';
import dsytrs2 from './../lib/index.js';

const N = 3;
const nrhs = 1;
const WORK = new Float64Array( N );

// Factor the symmetric indefinite matrix A (column-major) with dsytrf:
const A = new Float64Array( [ 1.0, 2.0, 3.0, 2.0, -4.0, 5.0, 3.0, 5.0, 6.0 ] );
const IPIV = new Int32Array( N );
dsytrf( 'column-major', 'upper', N, A, N, IPIV, 1, null );

// Solve A*X = B, where B = A * [ 1, 1, 1 ]^T, using the standard interface:
let B = new Float64Array( [ 6.0, 3.0, 14.0 ] );
let info = dsytrs2( 'column-major', 'upper', N, nrhs, A, N, IPIV, 1, B, N, WORK );
console.log( info ); // eslint-disable-line no-console
console.log( B ); // eslint-disable-line no-console

// Using the strided interface:
B = new Float64Array( [ 6.0, 3.0, 14.0 ] );
info = dsytrs2.strided( 'upper', N, nrhs, A, 1, N, 0, IPIV, 1, 0, B, 1, N, 0, WORK, 1, 0 );
console.log( info ); // eslint-disable-line no-console
console.log( B ); // eslint-disable-line no-console
