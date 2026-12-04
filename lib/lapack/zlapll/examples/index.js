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
import zlapll from './../lib/index.js';

// Parallel vectors (linearly dependent):
let x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0 ] );
let y = new Complex128Array( [ 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0 ] );
const ssmin = new Float64Array( 1 );

zlapll( 4, x, 1, y, 1, ssmin );
console.log( 'Parallel vectors ssmin:', ssmin[ 0 ] ); // eslint-disable-line no-console

// Independent vectors:
x = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
y = new Complex128Array( [ 0.0, 0.0, 1.0, 0.0, 0.0, 0.0 ] );

zlapll( 3, x, 1, y, 1, ssmin );
console.log( 'Orthogonal vectors ssmin:', ssmin[ 0 ] ); // eslint-disable-line no-console
