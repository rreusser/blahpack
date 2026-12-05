/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetc2 from './../../dgetc2/lib/index.js';
import dgesc2 from './../lib/index.js';

const N = 3;

// Column-major, nonsingular 3-by-3 matrix:
const A0 = [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 6.0 ];

// Factor A with complete pivoting:
const A = new Float64Array( A0 );
const IPIV = new Int32Array( N );
const JPIV = new Int32Array( N );
dgetc2( 'column-major', N, A, N, IPIV, 1, JPIV, 1 );
const scale = new Float64Array( 1 );

// Using the standard interface (solve A*x = scale*b):
let RHS = new Float64Array( [ 7.0, 7.0, 9.0 ] );
dgesc2( 'column-major', N, A, N, RHS, 1, IPIV, 1, JPIV, 1, scale );
console.log( RHS, scale ); // eslint-disable-line no-console

// Using the strided interface:
RHS = new Float64Array( [ 7.0, 7.0, 9.0 ] );
dgesc2.strided( N, A, 1, N, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
console.log( RHS, scale ); // eslint-disable-line no-console
