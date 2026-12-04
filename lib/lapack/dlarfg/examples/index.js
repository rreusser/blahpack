/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarfg from './../lib/base.js';

// Generate a Householder reflector for a 4-element vector [3; 4; 0; 0]:
const alpha = new Float64Array( [ 3.0 ] );
const x = new Float64Array( [ 4.0, 0.0, 0.0 ] );
const tau = new Float64Array( 1 );

dlarfg( 4, alpha, 0, x, 1, 0, tau, 0 );

console.log( 'beta (alpha on exit):', alpha[ 0 ] ); // eslint-disable-line no-console
// => beta (alpha on exit): -5

console.log( 'tau:', tau[ 0 ] ); // eslint-disable-line no-console
// => tau: 1.6

console.log( 'v:', x ); // eslint-disable-line no-console
// => v: Float64Array [ -0.8, 0, 0 ]
