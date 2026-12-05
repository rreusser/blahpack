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
import zdrscl from './../lib/index.js';

// Divide a complex vector by a real scalar (x := x / sa):
const N = 3;
const x = new Complex128Array( [ 2.0, 4.0, 6.0, 8.0, 10.0, 12.0 ] );

// Using the standard interface:
zdrscl( N, 2.0, x, 1 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
zdrscl.strided( N, 2.0, x, 1, 0 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console
