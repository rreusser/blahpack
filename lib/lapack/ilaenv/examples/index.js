/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ilaenv from './../lib/index.js';

console.log( ilaenv( 1, 'DGEQRF', ' ', 100, 100, -1, -1 ) );
// => 32

console.log( ilaenv.strided( 1, 'DGEQRF', ' ', 100, 100, -1, -1 ) );
// => 32
