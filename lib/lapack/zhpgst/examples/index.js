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
import zpptrf from '../../zpptrf/lib/index.js';
import zhpgst from './../lib/index.js';

// Hermitian positive-definite B (2x2), upper packed: b11, b12, b22
const BP = new Complex128Array( [ 4, 0, 1, 2, 10, 0 ] );
const AP = new Complex128Array( [ 5, 0, 1, -1, 3, 0 ] );

zpptrf( 'column-major', 'upper', 2, BP );

const info = zhpgst( 'column-major', 1, 'upper', 2, AP, BP );
console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'AP (interleaved):', reinterpret( AP, 0 ) ); // eslint-disable-line no-console
