/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlapy3 from './../lib/index.js';

// Using the standard interface:
let out = dlapy3( 1, 1, 1 );
console.log( out );

// Using the strided interface:
out = dlapy3.strided( 1, 1, 1 );
console.log( out );
