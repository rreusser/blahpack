/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarmm from './../lib/index.js';

// For modest infinity norms, no down-scaling is required:
const s1 = dlarmm( 1.0, 1.0, 1.0 );
console.log( s1 );

// When the product would overflow, dlarmm returns a smaller scaling factor:
const s2 = dlarmm( 1e308, 1.0, 1e307 );
console.log( s2 );

// When `bnorm > 1` and the product would overflow, the factor scales by 1 / bnorm:
const s3 = dlarmm( 1e308, 10.0, 1e307 );
console.log( s3 );
