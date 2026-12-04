/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlags2 from './../lib/index.js';

// Upper triangular A = [ 4 1; 0 3 ] and B = [ 2 1; 0 1 ]:

// Using the standard interface:
const csu = new Float64Array( 1 );
const snu = new Float64Array( 1 );
const csv = new Float64Array( 1 );
const snv = new Float64Array( 1 );
const csq = new Float64Array( 1 );
const snq = new Float64Array( 1 );

dlags2( true, 4.0, 1.0, 3.0, 2.0, 1.0, 1.0, csu, snu, csv, snv, csq, snq );
let out = {
	'csu': csu[ 0 ],
	'snu': snu[ 0 ],
	'csv': csv[ 0 ],
	'snv': snv[ 0 ],
	'csq': csq[ 0 ],
	'snq': snq[ 0 ]
};
console.log( out );

// Using the strided interface:
dlags2.strided( true, 4.0, 1.0, 3.0, 2.0, 1.0, 1.0, csu, snu, csv, snv, csq, snq );
out = {
	'csu': csu[ 0 ],
	'snu': snu[ 0 ],
	'csv': csv[ 0 ],
	'snv': snv[ 0 ],
	'csq': csq[ 0 ],
	'snq': snq[ 0 ]
};
console.log( out );
