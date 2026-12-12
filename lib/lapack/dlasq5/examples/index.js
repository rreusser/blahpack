/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq5 from './../lib/index.js';

// Apply one dqds (zero shift) transform to a qd array of order 4 (ping-pong layout, pp = 0):
const z = new Float64Array( [ 4.0, 4.0, 1.0, 1.0, 3.0, 3.0, 0.5, 0.5, 2.0, 2.0, 0.3, 0.3, 1.0, 1.0, 0.0, 0.0 ] );
const tau = new Float64Array( [ 0.0 ] ); // in/out: the shift
const dmin = new Float64Array( 1 );
const dmin1 = new Float64Array( 1 );
const dmin2 = new Float64Array( 1 );
const dn = new Float64Array( 1 );
const dnm1 = new Float64Array( 1 );
const dnm2 = new Float64Array( 1 );

// Using the standard interface:
dlasq5( 0, 3, z, 1, 0, tau, 0.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, 2.220446049250313e-16 );
let out = {
	'dmin': dmin[ 0 ],
	'dmin1': dmin1[ 0 ],
	'dmin2': dmin2[ 0 ],
	'dn': dn[ 0 ],
	'dnm1': dnm1[ 0 ],
	'dnm2': dnm2[ 0 ]
};
console.log( out );

// Using the strided interface:
dlasq5.strided( 0, 3, z, 1, 0, 0, tau, 0.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, 2.220446049250313e-16 );
out = {
	'dmin': dmin[ 0 ],
	'dmin1': dmin1[ 0 ],
	'dmin2': dmin2[ 0 ],
	'dn': dn[ 0 ],
	'dnm1': dnm1[ 0 ],
	'dnm2': dnm2[ 0 ]
};
console.log( out );
