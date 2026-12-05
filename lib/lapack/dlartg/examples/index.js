/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlartg from './../lib/index.js';

// Using the standard interface:
const c = new Float64Array( 1 );
const s = new Float64Array( 1 );
const r = new Float64Array( 1 );

dlartg( 1, 1, c, s, r );
let out = new Float64Array( [ c[ 0 ], s[ 0 ], r[ 0 ] ] );
console.log( out );

// Using the strided interface:
dlartg.strided( 1, 1, c, s, r );
out = new Float64Array( [ c[ 0 ], s[ 0 ], r[ 0 ] ] );
console.log( out );
