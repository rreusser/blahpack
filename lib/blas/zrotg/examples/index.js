/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zrotg from './../lib/index.js';

// Generate a complex Givens rotation which zeros `b` in [ a; b ] = [ 3; 4 ]:

// Using the standard interface:
let a = new Complex128Array( [ 3.0, 0.0 ] );
let b = new Complex128Array( [ 4.0, 0.0 ] );
let c = new Float64Array( 1 );
let s = new Complex128Array( 1 );
zrotg( a, b, c, s );
console.log( reinterpret( a, 0 ), c, reinterpret( s, 0 ) ); // eslint-disable-line no-console
// => r = 5, c = 0.6, s = 0.8

// Using the strided interface:
a = new Complex128Array( [ 3.0, 0.0 ] );
b = new Complex128Array( [ 4.0, 0.0 ] );
c = new Float64Array( 1 );
s = new Complex128Array( 1 );
zrotg.strided( a, 0, b, 0, c, 0, s, 0 );
console.log( reinterpret( a, 0 ), c, reinterpret( s, 0 ) ); // eslint-disable-line no-console
