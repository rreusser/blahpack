/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlabad from './../lib/index.js';

// Using the standard interface:
const small = new Float64Array( 1 );
const large = new Float64Array( 1 );

small[ 0 ] = 1;
large[ 0 ] = 1;
dlabad( small, large );
let out = {
	'small': small[ 0 ],
	'large': large[ 0 ]
};
console.log( out );

// Using the strided interface:
small[ 0 ] = 1;
large[ 0 ] = 1;
dlabad.strided( small, large );
out = {
	'small': small[ 0 ],
	'large': large[ 0 ]
};
console.log( out );
