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
import zpstrf from './../lib/index.js';

// 3x3 Hermitian positive semi-definite matrix A (column-major, upper storage):

// [10      (2+i)   (3-2i) ]

// [(2-i)    8      (1+i)  ]

// [(3+2i)  (1-i)    6     ]
const A = new Complex128Array( [ 10.0, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0, 8.0, 0.0, 0.0, 0.0, 3.0, -2.0, 1.0, 1.0, 6.0, 0.0 ] ); // eslint-disable-line max-len
const PIV = new Int32Array( 3 );
const RANK = new Int32Array( 1 );
const WORK = new Float64Array( 6 );

const info = zpstrf( 'column-major', 'upper', 3, A, 3, PIV, 1, RANK, -1.0, WORK );

console.log( 'info:', info );
console.log( 'A (factored):', reinterpret( A, 0 ) );
console.log( 'PIV:', PIV );
console.log( 'RANK:', RANK[ 0 ] );
