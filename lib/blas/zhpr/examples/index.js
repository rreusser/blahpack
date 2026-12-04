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
import { reinterpret } from '../../../util.js';
import zhpr from './../lib/index.js';

// Perform A = alpha*x*x^H + A for a 2x2 Hermitian matrix A in packed (upper) storage:
const x = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0 ] );

// Using the standard interface:
let AP = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
zhpr( 'column-major', 'upper', 2, 1.0, x, 1, AP );
console.log( reinterpret( AP, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
AP = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
zhpr.strided( 'upper', 2, 1.0, x, 1, 0, AP, 1, 0 );
console.log( reinterpret( AP, 0 ) ); // eslint-disable-line no-console
