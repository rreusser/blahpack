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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlaqr1 from './../lib/index.js';

const N = 3;

// 3-by-3 upper Hessenberg matrix (column-major):
const H = new Complex128Array( [ 4.0, 1.0, 1.0, 0.5, 0.0, 0.0, 3.0, -1.0, 2.0, 0.0, 1.0, 1.0, 2.0, 0.5, 1.0, -1.0, 3.0, 0.0 ] );
const s1 = new Complex128( 1.0, 0.5 );
const s2 = new Complex128( 2.0, -0.5 );
const v = new Complex128Array( N );

// Using the standard interface:
zlaqr1( 'column-major', N, H, N, s1, s2, v, 1 );
console.log( reinterpret( v, 0 ) );

// Using the strided interface:
zlaqr1.strided( N, H, 1, N, 0, s1, s2, v, 1, 0 );
console.log( reinterpret( v, 0 ) );
