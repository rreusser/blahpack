/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dggbak from './../lib/index.js';

// Scale right eigenvectors of a 3x2 matrix:
const LSCALE = new Float64Array( [ 1.0, 1.0, 1.0 ] );
const RSCALE = new Float64Array( [ 2.0, 3.0, 0.5 ] );
const V = new Float64Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );

const info = dggbak( 'column-major', 'scale', 'right', 3, 1, 3, LSCALE, 1, RSCALE, 1, 2, V, 3 );

console.log( 'info:', info ); // eslint-disable-line no-console
console.log( 'V:', V ); // eslint-disable-line no-console
