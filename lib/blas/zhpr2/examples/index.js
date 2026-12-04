/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zhpr2 from './../lib/index.js';

// Perform A = alpha*x*y^H + conj(alpha)*y*x^H + A for a 2x2 Hermitian matrix A in packed (upper) storage:
const x = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0 ] );
const y = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0 ] );
const alpha = new Complex128( 1.0, 0.0 );

// Using the standard interface:
let AP = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
zhpr2( 'column-major', 'upper', 2, alpha, x, 1, y, 1, AP );
console.log( reinterpret( AP, 0 ) ); // eslint-disable-line no-console

// Using the strided interface:
AP = new Complex128Array( [ 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 ] );
zhpr2.strided( 'upper', 2, alpha, x, 1, 0, y, 1, 0, AP, 1, 0 );
console.log( reinterpret( AP, 0 ) ); // eslint-disable-line no-console
