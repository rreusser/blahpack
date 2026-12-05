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
import zsptrf from './../lib/index.js';

// 3x3 complex symmetric matrix (lower packed):

// [ (4,1)   (2,-1)   (1,2)  ]

// [ (2,-1)  (5,0.5)  (3,-1) ]

// [ (1,2)   (3,-1)   (6,1)  ]
const AP = new Complex128Array( [ 4.0, 1.0, 2.0, -1.0, 1.0, 2.0, 5.0, 0.5, 3.0, -1.0, 6.0, 1.0 ] );
const IPIV = new Int32Array( 3 );

const info = zsptrf( 'column-major', 'lower', 3, AP, IPIV, 1 );

console.log( 'info:', info );
console.log( 'AP (factored):', reinterpret( AP, 0 ) );
console.log( 'IPIV:', IPIV );
