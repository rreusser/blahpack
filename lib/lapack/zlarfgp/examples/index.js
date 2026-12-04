/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarfgp from './../lib/index.js';

const alpha = new Complex128Array( [ 2.0, 1.0 ] );
const x = new Complex128Array( [ 1.0, -1.0, 0.5, 0.5 ] );
const tau = new Complex128Array( 1 );

// Compute the Householder reflector with non-negative beta:
zlarfgp( 3, alpha, x, 1, tau );

console.log( 'beta =', reinterpret( alpha, 0 ) ); // eslint-disable-line no-console
console.log( 'tau  =', reinterpret( tau, 0 ) ); // eslint-disable-line no-console
console.log( 'v    =', reinterpret( x, 0 ) ); // eslint-disable-line no-console
