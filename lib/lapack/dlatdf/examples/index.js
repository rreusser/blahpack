/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetc2 from './../../dgetc2/lib/index.js';
import dlatdf from './../lib/index.js';

const N = 3;

// LU-factor a nonsingular 3-by-3 matrix (column-major) with complete pivoting:
const Z = new Float64Array( [ 4.0, 1.0, 2.0, 1.0, 5.0, 1.0, 2.0, 1.0, 6.0 ] );
const IPIV = new Int32Array( N );
const JPIV = new Int32Array( N );
dgetc2( 'column-major', N, Z, N, IPIV, 1, JPIV, 1 );

const rdsum = new Float64Array( 1 );
const rdscal = new Float64Array( 1 );

// Using the standard interface:
let RHS = new Float64Array( [ 1.0, 2.0, 3.0 ] );
rdsum[ 0 ] = 1.0;
rdscal[ 0 ] = 1.0;
dlatdf( 'column-major', 1, N, Z, N, RHS, 1, rdsum, rdscal, IPIV, 1, JPIV, 1 );
let out = {
	'RHS': RHS,
	'rdsum': rdsum[ 0 ],
	'rdscal': rdscal[ 0 ]
};
console.log( out );

// Using the strided interface:
RHS = new Float64Array( [ 1.0, 2.0, 3.0 ] );
rdsum[ 0 ] = 1.0;
rdscal[ 0 ] = 1.0;
dlatdf.strided( 1, N, Z, 1, N, 0, RHS, 1, 0, rdsum, rdscal, IPIV, 1, 0, JPIV, 1, 0 );
out = {
	'RHS': RHS,
	'rdsum': rdsum[ 0 ],
	'rdscal': rdscal[ 0 ]
};
console.log( out );
