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
import zladiv from './../lib/index.js';

// Compute (1+2i) / (3-4i):
const x = new Complex128Array( [ 1.0, 2.0 ] );
const y = new Complex128Array( [ 3.0, -4.0 ] );
const out = new Complex128Array( 1 );

// Using the standard interface:
zladiv( x, y, out );
console.log( reinterpret( out, 0 ) ); // eslint-disable-line no-console

// Using the strided interface (operands stored at complex offsets):
const xs = new Complex128Array( [ 0.0, 0.0, 1.0, 2.0 ] );
const ys = new Complex128Array( [ 3.0, -4.0 ] );
const outs = new Complex128Array( 2 );
zladiv.strided( xs, 1, ys, 0, outs, 1 );
console.log( reinterpret( outs, 0 ) ); // eslint-disable-line no-console
