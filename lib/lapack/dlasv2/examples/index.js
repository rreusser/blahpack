/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasv2 from './../lib/index.js';

// Using the standard interface:
const ssmin = new Float64Array( 1 );
const ssmax = new Float64Array( 1 );
const snr = new Float64Array( 1 );
const csr = new Float64Array( 1 );
const snl = new Float64Array( 1 );
const csl = new Float64Array( 1 );

dlasv2( 1, 1, 1, ssmin, ssmax, snr, csr, snl, csl );
let out = {
	'ssmin': ssmin[ 0 ],
	'ssmax': ssmax[ 0 ],
	'snr': snr[ 0 ],
	'csr': csr[ 0 ],
	'snl': snl[ 0 ],
	'csl': csl[ 0 ]
};
console.log( out );

// Using the strided interface:
dlasv2.strided( 1, 1, 1, ssmin, ssmax, snr, csr, snl, csl );
out = {
	'ssmin': ssmin[ 0 ],
	'ssmax': ssmax[ 0 ],
	'snr': snr[ 0 ],
	'csr': csr[ 0 ],
	'snl': snl[ 0 ],
	'csl': csl[ 0 ]
};
console.log( out );
