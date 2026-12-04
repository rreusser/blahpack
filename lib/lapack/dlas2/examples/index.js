/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlas2 from './../lib/index.js';

// Using the standard interface:
const ssmin = new Float64Array( 1 );
const ssmax = new Float64Array( 1 );

dlas2( 1, 1, 1, ssmin, ssmax );
let out = new Float64Array( [ ssmin[ 0 ], ssmax[ 0 ] ] );
console.log( out );

// Using the strided interface:
dlas2.strided( 1, 1, 1, ssmin, ssmax );
out = new Float64Array( [ ssmin[ 0 ], ssmax[ 0 ] ] );
console.log( out );
