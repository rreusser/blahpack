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
import zlacgv from './../lib/index.js';

const N = 3;

// Using the standard interface:
let x = new Complex128Array( [ 1.0, 2.0, 3.0, -4.0, 5.0, 6.0 ] );
zlacgv( N, x, 1 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console

// Using the strided interface (conjugate every other element, starting at the second):
x = new Complex128Array( [ 1.0, 2.0, 3.0, -4.0, 5.0, 6.0, 7.0, 8.0 ] );
zlacgv.strided( 2, x, 2, 1 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console
