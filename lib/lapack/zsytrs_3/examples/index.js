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
import zsytrs3 from './../lib/index.js';

// 2x2 diagonal complex symmetric system. The diagonal entries are fully
// complex (no Hermitian constraint), so a complex scaling is required.
const A = new Complex128Array( [ 4.0, 1.0, 0.0, 0.0, 0.0, 0.0, 5.0, -1.0 ] );
const e = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0 ] );
const IPIV = new Int32Array( [ 0, 1 ] );
const B = new Complex128Array( [ 4.0, 1.0, 5.0, -1.0 ] );

zsytrs3( 'column-major', 'lower', 2, 1, A, 2, e, 1, IPIV, 1, B, 2 );
const Bv = reinterpret( B, 0 );
console.log( Bv[ 0 ], Bv[ 2 ] ); // eslint-disable-line no-console
