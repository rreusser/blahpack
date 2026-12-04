/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import iparmq from './../lib/index.js';

console.log( iparmq( 15, 'DLAQR0', 'SV', 200, 1, 200 ) );
// => 24

console.log( iparmq.strided( 15, 'DLAQR0', 'SV', 200, 1, 200 ) );
// => 24
