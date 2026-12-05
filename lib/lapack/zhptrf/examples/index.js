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
import zhptrf from './../lib/index.js';

// 3x3 Hermitian positive definite matrix (lower packed):

// [ 4       1-2i    3+i  ]

// [ 1+2i    5       2-i  ]

// [ 3-i     2+i     7    ]
const AP = new Complex128Array( [ 4, 0, 1, -2, 3, 1, 5, 0, 2, -1, 7, 0 ] );
const IPIV = new Int32Array( 3 );

const info = zhptrf( 'column-major', 'lower', 3, AP, IPIV, 1 );

console.log( 'info: %d', info );
console.log( 'AP (interleaved re/im):', reinterpret( AP, 0 ) );
console.log( 'IPIV:', IPIV );
