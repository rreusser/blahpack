/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpptrf from '../../dpptrf/lib/index.js';
import dpptri from './../lib/index.js';

// 3x3 SPD matrix A = [25 5 -5; 5 10 2; -5 2 6] in upper packed format:
const AP = new Float64Array( [ 25.0, 5.0, 10.0, -5.0, 2.0, 6.0 ] );

// Compute Cholesky factorization:
let info = dpptrf( 'column-major', 'upper', 3, AP );
console.log( 'dpptrf info: %d', info ); // eslint-disable-line no-console
console.log( 'U (packed):', AP ); // eslint-disable-line no-console

// Compute the inverse:
info = dpptri( 'column-major', 'upper', 3, AP );
console.log( 'dpptri info: %d', info ); // eslint-disable-line no-console
console.log( 'inv(A) (packed):', AP ); // eslint-disable-line no-console
