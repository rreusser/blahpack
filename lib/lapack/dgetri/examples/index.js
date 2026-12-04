/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetrf from './../../dgetrf/lib/index.js';
import dgetri from './../lib/index.js';

const N = 3;

// Column-major, nonsingular 3-by-3 matrix:
const A0 = [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 6.0 ];
const IPIV = new Int32Array( N );

// Using the standard interface (factor, then invert):
let A = new Float64Array( A0 );
dgetrf( 'column-major', N, N, A, N, IPIV, 1 );
let out = dgetri( 'column-major', N, A, N, IPIV, 1, null );
console.log( out, A ); // eslint-disable-line no-console

// Using the strided interface:
A = new Float64Array( A0 );
dgetrf.strided( N, N, A, 1, N, 0, IPIV, 1, 0 );
const WORK = new Float64Array( N );
out = dgetri.strided( N, A, 1, N, 0, IPIV, 1, 0, WORK, 1, 0 );
console.log( out, A ); // eslint-disable-line no-console
