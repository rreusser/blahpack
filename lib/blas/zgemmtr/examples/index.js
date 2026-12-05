/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zgemmtr from './../lib/index.js';

// Update only the upper triangle of C := alpha*A*B^H + beta*C (3-by-3 C, K = 2):
const A = new Complex128Array( [ 1.0, 1.0, 2.0, 0.0, 0.0, -1.0, 3.0, 0.0, 1.0, 2.0, -1.0, 1.0 ] ); // 3-by-2, column-major
const B = new Complex128Array( [ 0.5, 0.0, 1.0, -1.0, 2.0, 0.0, 0.0, 1.0, 1.0, 1.0, -2.0, 0.0 ] ); // 3-by-2, column-major
let C = new Complex128Array( 9 );
const alpha = new Complex128( 1.0, 0.0 );
const beta = new Complex128( 0.0, 0.0 );

// Using the standard interface (the strictly lower triangle of C is left as is):
zgemmtr( 'column-major', 'upper', 'no-transpose', 'conjugate-transpose', 3, 2, alpha, A, 3, B, 3, beta, C, 3 );
console.log( C ); // eslint-disable-line no-console

// Using the strided interface, updating the lower triangle:
C = new Complex128Array( 9 );
zgemmtr.strided( 'lower', 'no-transpose', 'conjugate-transpose', 3, 2, alpha, A, 1, 3, 0, B, 1, 3, 0, beta, C, 1, 3, 0 );
console.log( C ); // eslint-disable-line no-console
