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
import { reinterpret } from '../../../util.js';
import ztptri from './../lib/index.js';

// 2x2 upper triangular: A = [ (2,1) (1,0); (0,0) (3,-1) ]

// Packed column-major: [ (2,1), (1,0), (3,-1) ]
const AP = new Complex128Array( [ 2.0, 1.0, 1.0, 0.0, 3.0, -1.0 ] );

const info = ztptri( 'column-major', 'upper', 'non-unit', 2, AP );
console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'inverse (packed, interleaved re/im):', reinterpret( AP, 0 ) ); // eslint-disable-line no-console
