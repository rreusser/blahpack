/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaisnan from './../lib/index.js';

// Using the standard interface:
let out = dlaisnan( 1, 1 );
console.log( out );

// Using the strided interface:
out = dlaisnan.strided( 1, 1 );
console.log( out );
