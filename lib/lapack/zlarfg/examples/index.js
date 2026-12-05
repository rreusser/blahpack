/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarfg from './../lib/index.js';

// Generate an elementary reflector H such that H^H * [alpha; x] = [beta; 0]:
const N = 3;
let alpha = new Complex128Array( [ 3.0, 1.0 ] );
let x = new Complex128Array( [ 1.0, -2.0, 4.0, 0.5 ] );
let tau = new Complex128Array( 1 );

// Using the standard interface:
zlarfg( N, alpha, x, 1, tau );
console.log( reinterpret( alpha, 0 ), reinterpret( x, 0 ), reinterpret( tau, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
alpha = new Complex128Array( [ 3.0, 1.0 ] );
x = new Complex128Array( [ 1.0, -2.0, 4.0, 0.5 ] );
tau = new Complex128Array( 1 );
zlarfg.strided( N, alpha, 0, x, 1, 0, tau, 0 );
console.log( reinterpret( alpha, 0 ), reinterpret( x, 0 ), reinterpret( tau, 0 ) ); // eslint-disable-line no-console
