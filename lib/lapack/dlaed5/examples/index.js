/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaed5 from './../lib/index.js';

// Original eigenvalues (D[0] < D[1]) and unit-norm updating vector:
const D = new Float64Array( [ 1.0, 3.0 ] );
const Z = new Float64Array( [ 0.6, 0.8 ] );
const DELTA = new Float64Array( 2 );
const dlam = new Float64Array( 1 );
const rho = 0.5;

// Using the standard interface (first updated eigenvalue):
dlaed5( 1, D, 1, Z, 1, DELTA, 1, rho, dlam );
console.log( 'lambda1 = %d', dlam[ 0 ] );
console.log( DELTA );

// Using the strided interface (second updated eigenvalue):
dlaed5.strided( 2, D, 1, 0, Z, 1, 0, DELTA, 1, 0, rho, dlam );
console.log( 'lambda2 = %d', dlam[ 0 ] );
console.log( DELTA );
