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
import { reinterpret } from '../../../util.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zscal from './../lib/index.js';

// Scale a complex vector by a complex constant:
const alpha = new Complex128( 2.0, 0.0 );

// Using the standard interface:
let x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
zscal( 2, alpha, x, 1 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console
// => <Float64Array>[ 2.0, 4.0, 6.0, 8.0 ]

// Using the strided interface:
x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
zscal.strided( 2, alpha, x, 1, 0 );
console.log( reinterpret( x, 0 ) ); // eslint-disable-line no-console
// => <Float64Array>[ 2.0, 4.0, 6.0, 8.0 ]
