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
import zhprfs from './../lib/index.js';

// 2x2 Hermitian packed matrix (upper triangle):

// A = [ (4,0) (1,-1) ]

//     [ (1,1)  (5,0) ]
const AP = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 5.0, 0.0 ] );
const AFP = new Complex128Array( [ 4.0, 0.0, 1.0, -1.0, 5.0, 0.0 ] );
const IPIV = new Int32Array( [ 0, 1 ] );

const B = new Complex128Array( [ 1.0, 0.0, 2.0, 0.0 ] );
const X = new Complex128Array( [ 0.25, 0.0, 0.375, 0.0 ] );

const FERR = new Float64Array( 1 );
const BERR = new Float64Array( 1 );

const info = zhprfs.strided('upper', 2, 1, AP, 1, 0, AFP, 1, 0, IPIV, 1, 0, B, 1, 2, 0, X, 1, 2, 0, FERR, 1, 0, BERR, 1, 0, new Complex128Array( 4 ), 1, 0, new Float64Array( 2 ), 1, 0);

console.log( 'info = %d', info );
console.log( 'FERR = %f', FERR[ 0 ] );
console.log( 'BERR = %f', BERR[ 0 ] );
