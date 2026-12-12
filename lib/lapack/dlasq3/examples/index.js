/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq3 from './../lib/index.js';

// Perform one dqds step on a qd array of order 4 (ping-pong layout, pp = 0):
let z;
const n0 = new Int32Array( 1 );
const pp = new Int32Array( 1 );
const dmin = new Float64Array( 1 );
const sigma = new Float64Array( 1 );
const desig = new Float64Array( 1 );
const qmax = new Float64Array( 1 );
const nfail = new Int32Array( 1 );
const iter = new Int32Array( 1 );
const ndiv = new Int32Array( 1 );
const ttype = new Int32Array( 1 );
const dmin1 = new Float64Array( 1 );
const dmin2 = new Float64Array( 1 );
const dn = new Float64Array( 1 );
const dn1 = new Float64Array( 1 );
const dn2 = new Float64Array( 1 );
const g = new Float64Array( 1 );
const tau = new Float64Array( 1 );

z = new Float64Array( [ 4.0, 1.0, 4.0, 1.0, 3.0, 0.5, 3.0, 0.5, 2.0, 0.3, 2.0, 0.3, 1.0, 0.0, 1.0, 0.0 ] );
n0[ 0 ] = 3;
pp[ 0 ] = 0;
dmin[ 0 ] = 1.0;
sigma[ 0 ] = 0.0;
desig[ 0 ] = 0.0;
qmax[ 0 ] = 4.0;
nfail[ 0 ] = 0;
iter[ 0 ] = 0;
ndiv[ 0 ] = 0;
ttype[ 0 ] = 0;
dmin1[ 0 ] = 1.0;
dmin2[ 0 ] = 2.0;
dn[ 0 ] = 1.0;
dn1[ 0 ] = 2.0;
dn2[ 0 ] = 3.0;
g[ 0 ] = 0.0;
tau[ 0 ] = 0.0;

// Using the standard interface:
dlasq3( 0, n0, z, 1, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau );
let out = {
	'n0': n0[ 0 ],
	'pp': pp[ 0 ],
	'dmin': dmin[ 0 ],
	'sigma': sigma[ 0 ],
	'desig': desig[ 0 ],
	'qmax': qmax[ 0 ],
	'nfail': nfail[ 0 ],
	'iter': iter[ 0 ],
	'ndiv': ndiv[ 0 ],
	'ttype': ttype[ 0 ],
	'dmin1': dmin1[ 0 ],
	'dmin2': dmin2[ 0 ],
	'dn': dn[ 0 ],
	'dn1': dn1[ 0 ],
	'dn2': dn2[ 0 ],
	'g': g[ 0 ],
	'tau': tau[ 0 ],
	'z': z
};
console.log( out );

// Using the strided interface:
z = new Float64Array( [ 4.0, 1.0, 4.0, 1.0, 3.0, 0.5, 3.0, 0.5, 2.0, 0.3, 2.0, 0.3, 1.0, 0.0, 1.0, 0.0 ] );
n0[ 0 ] = 3;
pp[ 0 ] = 0;
dmin[ 0 ] = 1.0;
sigma[ 0 ] = 0.0;
desig[ 0 ] = 0.0;
qmax[ 0 ] = 4.0;
nfail[ 0 ] = 0;
iter[ 0 ] = 0;
ndiv[ 0 ] = 0;
ttype[ 0 ] = 0;
dmin1[ 0 ] = 1.0;
dmin2[ 0 ] = 2.0;
dn[ 0 ] = 1.0;
dn1[ 0 ] = 2.0;
dn2[ 0 ] = 3.0;
g[ 0 ] = 0.0;
tau[ 0 ] = 0.0;
dlasq3.strided( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau );
out = {
	'n0': n0[ 0 ],
	'pp': pp[ 0 ],
	'dmin': dmin[ 0 ],
	'sigma': sigma[ 0 ],
	'desig': desig[ 0 ],
	'qmax': qmax[ 0 ],
	'nfail': nfail[ 0 ],
	'iter': iter[ 0 ],
	'ndiv': ndiv[ 0 ],
	'ttype': ttype[ 0 ],
	'dmin1': dmin1[ 0 ],
	'dmin2': dmin2[ 0 ],
	'dn': dn[ 0 ],
	'dn1': dn1[ 0 ],
	'dn2': dn2[ 0 ],
	'g': g[ 0 ],
	'tau': tau[ 0 ],
	'z': z
};
console.log( out );
