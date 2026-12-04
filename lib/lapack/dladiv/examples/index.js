/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dladiv from './../lib/index.js';

// Using the standard interface:
const p = new Float64Array( 1 );
const q = new Float64Array( 1 );

dladiv( 1, 1, 1.0, 1, p, q );
let out = new Float64Array( [ p[ 0 ], q[ 0 ] ] );
console.log( out );

// Using the strided interface:
dladiv.strided( 1, 1, 1.0, 1, p, q );
out = new Float64Array( [ p[ 0 ], q[ 0 ] ] );
console.log( out );
