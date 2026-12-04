/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasd5 from './../lib/index.js';

// Compute the square root of the first eigenvalue of diag( D )^2 + rho * Z * Z^T, with 0 <= D[0] < D[1]:
const D = new Float64Array( [ 1.0, 2.0 ] );
const Z = new Float64Array( [ 0.6, 0.8 ] );
const DELTA = new Float64Array( 2 );
const WORK = new Float64Array( 2 );
const dsigma = new Float64Array( 1 );

// Using the standard interface:
dlasd5( 1, D, 1, Z, 1, DELTA, 1, 1.0, dsigma, WORK );
console.log( dsigma[ 0 ], DELTA, WORK ); // eslint-disable-line no-console

// Using the strided interface (second eigenvalue):
dlasd5.strided( 2, D, 1, 0, Z, 1, 0, DELTA, 1, 0, 1.0, dsigma, WORK, 1, 0 );
console.log( dsigma[ 0 ], DELTA, WORK ); // eslint-disable-line no-console
