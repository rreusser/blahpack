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
import zpptrf from './../lib/index.js';

// 3x3 HPD matrix in upper packed format (interleaved re/im):
const AP = new Complex128Array( [ 10, 0, 2, 1, 8, 0, 3, -2, 1, 1, 6, 0 ] );

const info = zpptrf( 'column-major', 'upper', 3, AP );

console.log( 'info: %d', info );
console.log( 'U (packed, interleaved re/im):', reinterpret( AP, 0 ) );
