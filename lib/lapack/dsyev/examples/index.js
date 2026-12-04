/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsyev from './../lib/index.js';

// Symmetric 3x3 matrix (column-major; only the upper triangle is referenced):
const N = 3;
const data = [ 4.0, 1.0, 2.0, 1.0, 3.0, 0.5, 2.0, 0.5, 5.0 ];
let A = new Float64Array( data );
const w = new Float64Array( N );
const WORK = new Float64Array( 3 * N );

// Using the standard interface:
let info = dsyev( 'column-major', 'compute-vectors', 'upper', N, A, N, w, 1, WORK );
console.log( info, w, A );

// Using the strided interface:
A = new Float64Array( data );
info = dsyev.strided( 'compute-vectors', 'upper', N, A, 1, N, 0, w, 1, 0, WORK, 1, 0 );
console.log( info, w, A );
