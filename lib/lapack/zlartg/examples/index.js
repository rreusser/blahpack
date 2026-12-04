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
import zlartg from './../lib/index.js';

// Generate a plane rotation such that [ c s; -conj(s) c ] * [ f; g ] = [ r; 0 ]:
const f = new Complex128Array( [ 3.0, 1.0 ] );
const g = new Complex128Array( [ 4.0, -2.0 ] );
const c = new Float64Array( 1 );
const s = new Complex128Array( 1 );
const r = new Complex128Array( 1 );

// Using the standard interface:
zlartg( f, g, c, s, r );
console.log( c[ 0 ], reinterpret( s, 0 ), reinterpret( r, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
zlartg.strided( f, 0, g, 0, c, 0, s, 0, r, 0 );
console.log( c[ 0 ], reinterpret( s, 0 ), reinterpret( r, 0 ) ); // eslint-disable-line no-console
