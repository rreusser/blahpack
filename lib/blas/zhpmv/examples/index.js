/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhpmv from './../lib/index.js';

// Perform y = alpha*A*x + beta*y for a 2x2 Hermitian matrix A in packed (upper) storage:
const AP = new Complex128Array( [ 1.0, 0.0, 2.0, 1.0, 3.0, 0.0 ] );
const x = new Complex128Array( [ 1.0, 0.0, 1.0, 0.0 ] );
const alpha = new Complex128( 1.0, 0.0 );
const beta = new Complex128( 0.0, 0.0 );

// Using the standard interface:
let y = new Complex128Array( 2 );
zhpmv( 'column-major', 'upper', 2, alpha, AP, x, 1, beta, y, 1 );
console.log( reinterpret( y, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
y = new Complex128Array( 2 );
zhpmv.strided( 'upper', 2, alpha, AP, 1, 0, x, 1, 0, beta, y, 1, 0 );
console.log( reinterpret( y, 0 ) ); // eslint-disable-line no-console
