/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zrscl from './../lib/index.js';


const x = new Complex128Array( [ 6.0, 8.0, 12.0, 16.0 ] );
const a = new Complex128( 2.0, 0.0 );

zrscl( 2, a, x, 1 );

const view = reinterpret( x, 0 );
console.log( 'Result: [%s]', view.join( ', ' ) ); // eslint-disable-line no-console
// => Result: [3, 4, 6, 8]
