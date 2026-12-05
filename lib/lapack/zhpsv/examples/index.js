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
import zhpsv from './../lib/index.js';

/*
* 3x3 Hermitian matrix (upper packed):
* [ 4       1+2i    2-i  ]
* [ 1-2i    5       3+i  ]
* [ 2+i     3-i     6    ]
*/
const AP = new Complex128Array( [ 4, 0, 1, 2, 5, 0, 2, -1, 3, 1, 6, 0 ] );

// Right-hand side b:
const B = new Complex128Array( [ 1, 0, 0, 1, 1, -1 ] );
const IPIV = new Int32Array( 3 );

const info = zhpsv( 'column-major', 'upper', 3, 1, AP, IPIV, 1, B, 3 );

console.log( 'info: %d', info );
console.log( 'x (interleaved re/im):', reinterpret( B, 0 ) );
console.log( 'IPIV:', IPIV );
