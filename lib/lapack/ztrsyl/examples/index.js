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
import ztrsyl from './../lib/index.js';

const N = 2;

// Complex upper triangular matrices A and B (column-major):
const A = new Complex128Array( [ 4.0, 1.0, 0.0, 0.0, 1.0, 0.5, 5.0, -1.0 ] );
const B = new Complex128Array( [ 7.0, 0.0, 0.0, 0.0, 2.0, 1.0, 8.0, 2.0 ] );

// Right-hand side:
const C0 = [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0, 4.0, 0.5 ];
const scale = new Float64Array( 1 );

// Using the standard interface (solve A*X + X*B = scale*C):
let C = new Complex128Array( C0 );
let info = ztrsyl( 'column-major', 'no-transpose', 'no-transpose', 1, N, N, A, N, B, N, C, N, scale );
console.log( info, scale[ 0 ], reinterpret( C, 0 ) );

// Using the strided interface:
C = new Complex128Array( C0 );
info = ztrsyl.strided( 'no-transpose', 'no-transpose', 1, N, N, A, 1, N, 0, B, 1, N, 0, C, 1, N, 0, scale );
console.log( info, scale[ 0 ], reinterpret( C, 0 ) );
