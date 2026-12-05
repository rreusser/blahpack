/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import disnan from './../lib/index.js';

// Using the standard interface:
let out = disnan( 1 );
console.log( out );

// Using the strided interface:
out = disnan.strided( 1 );
console.log( out );
