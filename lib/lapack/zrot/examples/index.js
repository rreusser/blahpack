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
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import zrot from './../lib/index.js';

const N = 3;
const cx = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0, 1.0, 1.0 ] );
const cy = new Complex128Array( [ 0.0, 0.0, 1.0, 0.0, 0.0, -1.0 ] );

// Rotation with c = 0.6 and s = 0.8i (c^2 + |s|^2 = 1):
const s = new Complex128( 0.0, 0.8 );

// Using the standard interface:
let out = zrot( N, cx, 1, cy, 1, 0.6, s );
console.log( out );

// Using the strided interface:
out = zrot.strided( N, cx, 1, 0, cy, 1, 0, 0.6, s );
console.log( out );
