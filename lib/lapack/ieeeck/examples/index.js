/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ieeeck from './../lib/index.js';

console.log( ieeeck( 1, 0.0, 1.0 ) );
// => 1

console.log( ieeeck.strided( 1, 0.0, 1.0 ) );
// => 1
