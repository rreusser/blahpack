/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarfgp from './../lib/index.js';

const alpha = new Float64Array( [ 3.0 ] );
const x = new Float64Array( [ 4.0, 0.0, 0.0 ] );
const tau = new Float64Array( 1 );

// Compute the reflector so that applying H to ( alpha, x ) gives ( beta, 0 ) with beta >= 0:
dlarfgp( 4, alpha, x, 1, tau );

console.log( 'beta = %d', alpha[ 0 ] ); // eslint-disable-line no-console
console.log( 'tau  = %d', tau[ 0 ] ); // eslint-disable-line no-console
console.log( 'v    =', x ); // eslint-disable-line no-console
