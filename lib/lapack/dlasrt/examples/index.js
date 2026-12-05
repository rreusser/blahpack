/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasrt from './../lib/index.js';

const d = new Float64Array( [ 3.0, -1.0, 4.0, 1.0, -5.0, 9.0, 2.0, 6.0 ] );
const N = d.length;

// Using the standard interface (sort in increasing order):
dlasrt( 'increasing', N, d, 1 );
console.log( d ); // eslint-disable-line no-console

// Using the strided interface (sort in decreasing order):
dlasrt.strided( 'decreasing', N, d, 1, 0 );
console.log( d ); // eslint-disable-line no-console
