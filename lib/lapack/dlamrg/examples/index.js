/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlamrg from './../lib/index.js';

// Two sorted sublists: [ 1, 3, 5 ] (ascending) and [ 6, 4, 2 ] (descending):
const a = new Float64Array( [ 1.0, 3.0, 5.0, 6.0, 4.0, 2.0 ] );
const INDEX = new Int32Array( 6 );

// Using the standard interface:
let out = dlamrg( 3, 3, a, 1, 1, -1, INDEX, 1 );
console.log( out );

// Using the strided interface:
out = dlamrg.strided( 3, 3, a, 1, 0, 1, -1, INDEX, 1, 0 );
console.log( out );
