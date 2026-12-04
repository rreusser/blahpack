/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zlaev2 from './../lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';

const rt1 = new Float64Array( 1 );
const rt2 = new Float64Array( 1 );
const cs1 = new Float64Array( 1 );
const sn1 = new Complex128Array( 1 );
const sn1v = reinterpret( sn1, 0 );

const a = new Complex128( 5.0, 0.0 );
const b = new Complex128( 1.0, 2.0 );
const c = new Complex128( 3.0, 0.0 );

zlaev2( a, b, c, rt1, rt2, cs1, sn1 );
console.log( 'rt1:', rt1[ 0 ] );
console.log( 'rt2:', rt2[ 0 ] );
console.log( 'cs1:', cs1[ 0 ] );
console.log( 'sn1:', sn1v[ 0 ], '+', sn1v[ 1 ], 'i' );
