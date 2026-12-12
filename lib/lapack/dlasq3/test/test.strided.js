/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlasq3 from './../lib/strided.js';

// FIXTURES //

import n0_lt_i0 from './fixtures/n0_lt_i0.json' with { type: 'json' };
import inf_q1_minnum from './fixtures/inf_q1_minnum.json' with { type: 'json' };
import n0_eq_i0 from './fixtures/n0_eq_i0.json' with { type: 'json' };
import n0_eq_i0_plus_1 from './fixtures/n0_eq_i0_plus_1.json' with { type: 'json' };
import basic_n4_pp0 from './fixtures/basic_n4_pp0.json' with { type: 'json' };
import basic_n5_pp0 from './fixtures/basic_n5_pp0.json' with { type: 'json' };
import pp2_reset from './fixtures/pp2_reset.json' with { type: 'json' };
import dmin_negative_reversal from './fixtures/dmin_negative_reversal.json' with { type: 'json' };
import non_ieee from './fixtures/non_ieee.json' with { type: 'json' };
import deflation_last from './fixtures/deflation_last.json' with { type: 'json' };
import n3_minimal from './fixtures/n3_minimal.json' with { type: 'json' };
import nan_q1_tau_zero from './fixtures/nan_q1_tau_zero.json' with { type: 'json' };
import deflate1_pp1 from './fixtures/deflate1_pp1.json' with { type: 'json' };
import two_by_two_swap from './fixtures/two_by_two_swap.json' with { type: 'json' };
import two_by_two_signed_zeros from './fixtures/two_by_two_signed_zeros.json' with { type: 'json' };
import two_by_two_tol2_tie from './fixtures/two_by_two_tol2_tie.json' with { type: 'json' };
import deflate_tie_nn5 from './fixtures/deflate_tie_nn5.json' with { type: 'json' };
import deflate_tie_nn4 from './fixtures/deflate_tie_nn4.json' with { type: 'json' };
import deflate_tie_nn9 from './fixtures/deflate_tie_nn9.json' with { type: 'json' };
import deflate_tie_nn8 from './fixtures/deflate_tie_nn8.json' with { type: 'json' };
import reverse_tie from './fixtures/reverse_tie.json' with { type: 'json' };
import i0_2_case4_loop from './fixtures/i0_2_case4_loop.json' with { type: 'json' };
import reverse_short_hidden_convergence from './fixtures/reverse_short_hidden_convergence.json' with { type: 'json' };
import hidden_convergence_tie from './fixtures/hidden_convergence_tie.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

// TESTS //

test( 'dlasq3: main export is a function', function t() {
	assert.strictEqual( typeof dlasq3, 'function' );
});

test( 'dlasq3: n0_lt_i0 — immediate return', function t() {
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

	const tc = n0_lt_i0;
	const z = new Float64Array( [ 4.0, 1.0, 4.0, 1.0 ] );
	n0[ 0 ] = 0;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 0.5;
	sigma[ 0 ] = 0.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 0.5;
	dmin2[ 0 ] = 0.5;
	dn[ 0 ] = 0.5;
	dn1[ 0 ] = 0.5;
	dn2[ 0 ] = 0.5;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 1, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( sigma[ 0 ], tc.sigma, 1e-14, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-14, 'desig' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
});

test( 'dlasq3: n0_eq_i0 — deflate single eigenvalue', function t() {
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

	const tc = n0_eq_i0;
	const z = new Float64Array( [ 4.0, 1.0, 4.0, 1.0 ] );
	n0[ 0 ] = 0;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 0.5;
	sigma[ 0 ] = 1.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 0.5;
	dmin2[ 0 ] = 0.5;
	dn[ 0 ] = 0.5;
	dn1[ 0 ] = 0.5;
	dn2[ 0 ] = 0.5;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assertClose( z[ 0 ], tc.z1, 1e-14, 'z[0]' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-14, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-14, 'desig' );
	assert.equal( iter[ 0 ], tc.iter );
});

test( 'dlasq3: n0_eq_i0_plus_1 — 2-eigenvalue deflation', function t() {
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

	const tc = n0_eq_i0_plus_1;
	const z = new Float64Array([
		4.0,
		0.5,
		4.0,
		0.5,
		3.0,
		0.0,
		3.0,
		0.0
	]);
	n0[ 0 ] = 1;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 0.5;
	sigma[ 0 ] = 1.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 0.5;
	dmin2[ 0 ] = 0.5;
	dn[ 0 ] = 3.0;
	dn1[ 0 ] = 4.0;
	dn2[ 0 ] = 0.5;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assertClose( sigma[ 0 ], tc.sigma, 1e-14, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-14, 'desig' );
	assertArrayClose( z, tc.z, 1e-14, 'z' );
	assert.equal( iter[ 0 ], tc.iter );
});

test( 'dlasq3: basic_n4_pp0 — main dqds path', function t() {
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

	const tc = basic_n4_pp0;
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		1.0,
		0.0,
		1.0,
		0.0
	]);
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
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assertClose( qmax[ 0 ], tc.qmax, 1e-12, 'qmax' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( dmin1[ 0 ], tc.dmin1, 1e-12, 'dmin1' );
	assertClose( dmin2[ 0 ], tc.dmin2, 1e-12, 'dmin2' );
	assertClose( dn[ 0 ], tc.dn, 1e-12, 'dn' );
	assertClose( dn1[ 0 ], tc.dn1, 1e-12, 'dn1' );
	assertClose( dn2[ 0 ], tc.dn2, 1e-12, 'dn2' );
	assertClose( g[ 0 ], tc.g, 1e-12, 'g' );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: basic_n5_pp0 — larger problem', function t() {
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

	const tc = basic_n5_pp0;
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		5.0,
		0.3,
		5.0,
		0.3,
		2.0,
		0.2,
		2.0,
		0.2,
		1.5,
		0.0,
		1.5,
		0.0
	]);
	n0[ 0 ] = 4;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 1.5;
	sigma[ 0 ] = 0.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 5.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 1.5;
	dmin2[ 0 ] = 2.0;
	dn[ 0 ] = 1.5;
	dn1[ 0 ] = 2.0;
	dn2[ 0 ] = 5.0;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assertClose( qmax[ 0 ], tc.qmax, 1e-12, 'qmax' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( dmin1[ 0 ], tc.dmin1, 1e-12, 'dmin1' );
	assertClose( dmin2[ 0 ], tc.dmin2, 1e-12, 'dmin2' );
	assertClose( dn[ 0 ], tc.dn, 1e-12, 'dn' );
	assertClose( dn1[ 0 ], tc.dn1, 1e-12, 'dn1' );
	assertClose( dn2[ 0 ], tc.dn2, 1e-12, 'dn2' );
	assertClose( g[ 0 ], tc.g, 1e-12, 'g' );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: pp2_reset — pp=2 gets reset to 0', function t() {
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

	const tc = pp2_reset;
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	n0[ 0 ] = 3;
	pp[ 0 ] = 2;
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
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: dmin_negative_reversal — reversal path', function t() {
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

	const tc = dmin_negative_reversal;
	const z = new Float64Array([
		1.0,
		0.5,
		1.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		3.0,
		0.2,
		3.0,
		0.2,
		4.0,
		0.0,
		4.0,
		0.0
	]);
	n0[ 0 ] = 3;
	pp[ 0 ] = 0;
	dmin[ 0 ] = -0.1;
	sigma[ 0 ] = 0.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 1.0;
	dmin2[ 0 ] = 2.0;
	dn[ 0 ] = 4.0;
	dn1[ 0 ] = 3.0;
	dn2[ 0 ] = 2.0;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assertClose( qmax[ 0 ], tc.qmax, 1e-12, 'qmax' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( dmin1[ 0 ], tc.dmin1, 1e-12, 'dmin1' );
	assertClose( dmin2[ 0 ], tc.dmin2, 1e-12, 'dmin2' );
	assertClose( dn[ 0 ], tc.dn, 1e-12, 'dn' );
	assertClose( dn1[ 0 ], tc.dn1, 1e-12, 'dn1' );
	assertClose( dn2[ 0 ], tc.dn2, 1e-12, 'dn2' );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: non_ieee — non-IEEE arithmetic path', function t() {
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

	const tc = non_ieee;
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		1.0,
		0.0,
		1.0,
		0.0
	]);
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
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, false, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: deflation_last — deflation of last eigenvalue', function t() {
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

	const tc = deflation_last;
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		5.0,
		1.0e-30,
		5.0,
		1.0e-30,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	n0[ 0 ] = 4;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 1.0;
	sigma[ 0 ] = 0.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 5.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 1.0;
	dmin2[ 0 ] = 2.0;
	dn[ 0 ] = 1.0;
	dn1[ 0 ] = 5.0;
	dn2[ 0 ] = 2.0;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assert.equal( pp[ 0 ], tc.pp );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: n3_minimal — minimal 3-element problem', function t() {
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

	const tc = n3_minimal;
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	n0[ 0 ] = 2;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 2.0;
	sigma[ 0 ] = 0.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 2.0;
	dmin2[ 0 ] = 3.0;
	dn[ 0 ] = 2.0;
	dn1[ 0 ] = 3.0;
	dn2[ 0 ] = 4.0;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], tc.n0 - 1 );
	assertClose( dmin[ 0 ], tc.dmin, 1e-12, 'dmin' );
	assertClose( sigma[ 0 ], tc.sigma, 1e-12, 'sigma' );
	assertClose( desig[ 0 ], tc.desig, 1e-12, 'desig' );
	assert.equal( nfail[ 0 ], tc.nfail );
	assert.equal( iter[ 0 ], tc.iter );
	assert.equal( ndiv[ 0 ], tc.ndiv );
	assert.equal( ttype[ 0 ], tc.ttype );
	assertClose( tau[ 0 ], tc.tau, 1e-12, 'tau' );
	assertArrayClose( z, tc.z, 1e-12, 'z' );
});

test( 'dlasq3: 2eig_swap — 2-eigenvalue deflation with swap', function t() {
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

	const z = new Float64Array([
		1.0,
		0.5,
		1.0,
		0.5,
		3.0,
		0.0,
		3.0,
		0.0
	]);
	n0[ 0 ] = 1;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 0.5;
	sigma[ 0 ] = 1.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 0.5;
	dmin2[ 0 ] = 0.5;
	dn[ 0 ] = 3.0;
	dn1[ 0 ] = 4.0;
	dn2[ 0 ] = 0.5;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], -1 );
	assertClose( sigma[ 0 ], 1.0, 1e-14, 'sigma' );
});

test( 'dlasq3: 2eig_s_le_t — 2-eigenvalue deflation s<=t branch', function t() {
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

	const z = new Float64Array([
		4.0,
		0.5,
		4.0,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	n0[ 0 ] = 1;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 0.5;
	sigma[ 0 ] = 1.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 4.0;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 0.5;
	dmin2[ 0 ] = 0.5;
	dn[ 0 ] = 2.0;
	dn1[ 0 ] = 4.0;
	dn2[ 0 ] = 0.5;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.equal( n0[ 0 ], -1 );
	assertClose( sigma[ 0 ], 1.0, 1e-14, 'sigma' );
});

test( 'dlasq3: tau_lt_sigma — tau < sigma path in sigma update', function t() {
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

	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	n0[ 0 ] = 3;
	pp[ 0 ] = 0;
	dmin[ 0 ] = 1.0;
	sigma[ 0 ] = 5.0;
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
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.ok( tau[ 0 ] < sigma[ 0 ], 'tau should be less than sigma' );
	assert.ok( dmin[ 0 ] >= 0, 'dmin should be non-negative' );
});

test( 'dlasq3: ttype_lt_neg22 — tau set to zero after repeated failures', function t() { // eslint-disable-line max-len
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

	const z = new Float64Array([
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.01,
		0.0,
		0.01,
		0.0
	]);
	n0[ 0 ] = 3;
	pp[ 0 ] = 0;
	dmin[ 0 ] = -1.0;
	sigma[ 0 ] = 0.0;
	desig[ 0 ] = 0.0;
	qmax[ 0 ] = 0.01;
	nfail[ 0 ] = 0;
	iter[ 0 ] = 0;
	ndiv[ 0 ] = 0;
	ttype[ 0 ] = 0;
	dmin1[ 0 ] = 0.01;
	dmin2[ 0 ] = 0.01;
	dn[ 0 ] = 0.01;
	dn1[ 0 ] = 0.01;
	dn2[ 0 ] = 0.01;
	g[ 0 ] = 0.0;
	tau[ 0 ] = 0.0;
	dlasq3( 0, n0, z, 1, 0, pp, dmin, sigma, desig, qmax, nfail, iter, ndiv, true, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau ); // eslint-disable-line max-len
	assert.ok( nfail[ 0 ] >= 3, 'should have at least 3 failures' );
	assert.ok( dmin[ 0 ] >= 0, 'dmin should converge to non-negative' );
	assertClose( tau[ 0 ], 0.0, 1e-14, 'tau should be zero after safe fallback' ); // eslint-disable-line max-len
});


// FUNCTIONS (exit-path tests) //

/**
* Calls `dlasq3` with `i0 = 0` (0-based), IEEE arithmetic and the given state, returning the output state.
*
* @private
* @param {Float64Array} z - qd array (modified in place)
* @param {Object} s - input state (`n0` 0-based, `pp`, `dmin`, `sigma`, `desig`, `dmin1`, `dmin2`, `dn`, `dn1`, `dn2`)
* @returns {Object} output state
*/
function callQ3( z, s ) {
	const o = {
		'n0': new Int32Array( [ s.n0 ] ),
		'pp': new Int32Array( [ s.pp ] ),
		'dmin': new Float64Array( [ s.dmin ] ),
		'sigma': new Float64Array( [ s.sigma ] ),
		'desig': new Float64Array( [ s.desig ] ),
		'qmax': new Float64Array( [ 10.0 ] ),
		'nfail': new Int32Array( 1 ),
		'iter': new Int32Array( 1 ),
		'ndiv': new Int32Array( 1 ),
		'ttype': new Int32Array( 1 ),
		'dmin1': new Float64Array( [ s.dmin1 ] ),
		'dmin2': new Float64Array( [ s.dmin2 ] ),
		'dn': new Float64Array( [ s.dn ] ),
		'dn1': new Float64Array( [ s.dn1 ] ),
		'dn2': new Float64Array( [ s.dn2 ] ),
		'g': new Float64Array( 1 ),
		'tau': new Float64Array( 1 )
	};
	dlasq3( 0, o.n0, z, 1, 0, o.pp, o.dmin, o.sigma, o.desig, o.qmax, o.nfail, o.iter, o.ndiv, true, o.ttype, o.dmin1, o.dmin2, o.dn, o.dn1, o.dn2, o.g, o.tau ); // eslint-disable-line max-len
	return {
		'n0': o.n0[ 0 ],
		'pp': o.pp[ 0 ],
		'dmin': o.dmin[ 0 ],
		'sigma': o.sigma[ 0 ],
		'desig': o.desig[ 0 ],
		'tau': o.tau[ 0 ],
		'iter': o.iter[ 0 ]
	};
}

/**
* Builds a qd array whose ping and pong copies are equal.
*
* @private
* @param {Array} q - q values
* @param {Array} e - e values
* @returns {Float64Array} qd array
*/
function qdBoth( q, e ) {
	const z = new Float64Array( 4 * q.length );
	let i;
	for ( i = 0; i < q.length; i++ ) {
		z[ 4 * i ] = q[ i ];
		z[ ( 4 * i ) + 1 ] = q[ i ];
		z[ ( 4 * i ) + 2 ] = e[ i ];
		z[ ( 4 * i ) + 3 ] = e[ i ];
	}
	return z;
}


// TESTS (exit-path tests) //

test( 'dlasq3: pp=1 is kept (only pp=2 is reset) and mirrors the pp=0 transform', function t() {
	let i;

	// With equal ping/pong copies, the pp=1 run must produce the pp=0 result with every (q, qq) and (e, ee) pair swapped. Resetting pp=1 to 0 at label 50 would instead reproduce the pp=0 array unswapped.
	const q = [ 5.0, 4.0, 3.0, 2.0, 1.0 ];
	const e = [ 0.6, 0.5, 0.4, 0.3, 0.0 ];
	const st = {
		'n0': 4,
		'pp': 0,
		'dmin': -0.0,
		'sigma': 0.0,
		'desig': 0.0,
		'dmin1': 0.0,
		'dmin2': 0.0,
		'dn': 0.0,
		'dn1': 0.0,
		'dn2': 0.0
	};
	const z0 = qdBoth( q, e );
	const r0 = callQ3( z0, st );
	st.pp = 1;
	const z1 = qdBoth( q, e );
	const r1 = callQ3( z1, st );
	assert.equal( r0.pp, 0, 'pp=0 kept' );
	assert.equal( r1.pp, 1, 'pp=1 kept' );
	assert.equal( r1.iter, 1, 'one dqds step taken' );
	assert.equal( r1.n0, r0.n0, 'n0' );
	assert.equal( r1.dmin, r0.dmin, 'dmin' );
	assert.equal( r1.sigma, r0.sigma, 'sigma' );
	assert.equal( r1.tau, r0.tau, 'tau' );
	for ( i = 0; i < z0.length; i += 2 ) {
		assert.equal( z1[ i ], z0[ i + 1 ], 'z1[' + i + '] mirrors z0[' + ( i + 1 ) + ']' );
		assert.equal( z1[ i + 1 ], z0[ i ], 'z1[' + ( i + 1 ) + '] mirrors z0[' + i + ']' );
	}
	assert.notEqual( z0[ 1 ], z0[ 0 ], 'the transform changed the pong copy' );
});

test( 'dlasq3: convergence hidden by negative DN still adds TAU to SIGMA (label 90)', function t() {
	// DMIN < 0, DMIN1 > 0, tiny last e and |DN| < TOL*SIGMA: the Fortran zeroes the last e, sets DMIN = 0 and goes to label 90, which accumulates TAU into SIGMA (with DESIG as the compensation term).
	const sigma = 1498.5075702048875;
	const z = qdBoth( [ 3.28395471572876, 0.4180071115493774, 3.690054512023926, 1.2630384967640179e-7 ], [ 0.04908764362335205, 0.9032941460609436, 1.3384829459904966e-14, 0.0 ] ); // eslint-disable-line max-len
	const r = callQ3( z, {
		'n0': 3,
		'pp': 0,
		'dmin': 1.2630384967640179e-7,
		'sigma': sigma,
		'desig': 0.0,
		'dmin1': 3.690054512023926,
		'dmin2': 0.4180071115493774,
		'dn': 1.2630384967640179e-7,
		'dn1': 3.690054512023926,
		'dn2': 0.4180071115493774
	});
	assert.equal( r.dmin, 0.0, 'dmin set to zero' );
	assert.equal( z[ 13 ], 0.0, 'Z(4*(N0-1)-PP+2) zeroed' );
	assert.ok( r.tau > 1e-9, 'a nonzero shift was applied (tau = ' + r.tau + ')' );
	assert.equal( r.sigma, sigma + r.tau, 'sigma = sigma + tau' );
	assert.equal( r.desig, r.tau - ( r.sigma - sigma ), 'desig = compensation term' );
});

test( 'dlasq3: inf_q1_minnum (an infinite first q: MIN ignores NaN, as gfortran\'s does, so DMIN = Inf and a shift is taken; ticket 0058)', function t() {
	const tc = inf_q1_minnum;
	const z = qdBoth( [ Infinity, 3.0, 2.0, 1.0 ], [ 1.0, 0.5, 0.25, 0.0 ] );
	const r = callQ3( z, {
		'n0': 3,
		'pp': 0,
		'dmin': 1.0,
		'sigma': 1.0,
		'desig': 0.25,
		'dmin1': 2.0,
		'dmin2': 1.0,
		'dn': 1.0,
		'dn1': 2.0,
		'dn2': 3.0
	});
	let i;
	assert.equal( r.n0, tc.n0 - 1, 'n0' );
	assert.equal( r.dmin, ( tc.dmin_is_inf === 1 ) ? Infinity : NaN, 'dmin' );
	assert.equal( r.sigma, tc.sigma, 'sigma' );
	assert.equal( r.desig, tc.desig, 'desig' );
	assert.equal( r.iter, tc.iter, 'iter' );
	assert.equal( r.tau, tc.tau, 'tau' );
	// The fixture prints the infinite q(1) entries as -1 and NaN entries as 0 (flagged in z_nan).
	for ( i = 0; i < 16; i++ ) {
		if ( tc.z_nan[ i ] === 1 ) {
			assert.ok( Number.isNaN( z[ i ] ), 'z[' + i + '] is NaN, got ' + z[ i ] );
		} else if ( i < 2 ) {
			assert.equal( z[ i ], Infinity, 'z[' + i + ']' );
		} else {
			assert.equal( z[ i ], tc.z[ i ], 'z[' + i + ']' );
		}
	}
});

test( 'dlasq3: deflation ties, the 2x2 formula, the reversal, the hidden-convergence test, and a shift that depends on i0 match the reference exactly, at any stride and offset', function t() {
	const cases = [ deflate1_pp1, two_by_two_swap, two_by_two_signed_zeros, two_by_two_tol2_tie, deflate_tie_nn5, deflate_tie_nn4, deflate_tie_nn9, deflate_tie_nn8, reverse_tie, reverse_short_hidden_convergence, hidden_convergence_tie, i0_2_case4_loop ];

	// The Fortran ran each case with I0 = 1 (0-based i0 = 0), except i0_2_case4_loop with I0 = 2, whose DLASQ4 case-4 loop runs down to its I0-dependent bound
	const I0 = {
		'i0_2_case4_loop': 1
	};
	const strides = [ 1, 2, -1 ];
	let stride;
	let tc;
	let o;
	let z;
	let k;
	let i;
	let j;
	let r;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		r = tc.in_reals;
		for ( i = 0; i < strides.length; i++ ) {
			stride = strides[ i ];
			z = new Float64Array( 3 + ( 24 * Math.abs( stride ) ) );
			z.fill( NaN );
			o = {
				'offset': ( stride < 0 ) ? 3 + ( 23 * -stride ) : 3,
				'n0': new Int32Array( [ tc.in_ints[ 0 ] - 1 ] ),
				'pp': new Int32Array( [ tc.in_ints[ 1 ] ] ),
				'dmin': new Float64Array( [ r[ 0 ] ] ),
				'sigma': new Float64Array( [ r[ 1 ] ] ),
				'desig': new Float64Array( [ r[ 2 ] ] ),
				'qmax': new Float64Array( [ r[ 3 ] ] ),
				'nfail': new Int32Array( 1 ),
				'iter': new Int32Array( 1 ),
				'ndiv': new Int32Array( 1 ),
				'ttype': new Int32Array( [ tc.in_ints[ 2 ] ] ),
				'dmin1': new Float64Array( [ r[ 4 ] ] ),
				'dmin2': new Float64Array( [ r[ 5 ] ] ),
				'dn': new Float64Array( [ r[ 6 ] ] ),
				'dn1': new Float64Array( [ r[ 7 ] ] ),
				'dn2': new Float64Array( [ r[ 8 ] ] ),
				'g': new Float64Array( [ r[ 9 ] ] ),
				'tau': new Float64Array( [ r[ 10 ] ] )
			};
			for ( j = 0; j < 24; j++ ) {
				z[ o.offset + ( j * stride ) ] = tc.zin[ j ];
			}
			dlasq3( I0[ tc.name ] || 0, o.n0, z, stride, o.offset, o.pp, o.dmin, o.sigma, o.desig, o.qmax, o.nfail, o.iter, o.ndiv, tc.in_ints[ 3 ] === 1, o.ttype, o.dmin1, o.dmin2, o.dn, o.dn1, o.dn2, o.g, o.tau ); // eslint-disable-line max-len
			assert.deepStrictEqual( [ o.n0[ 0 ], o.pp[ 0 ], o.nfail[ 0 ], o.iter[ 0 ], o.ndiv[ 0 ], o.ttype[ 0 ] ], [ tc.n0 - 1, tc.pp, tc.nfail, tc.iter, tc.ndiv, tc.ttype ], tc.name + ' n0, pp, nfail, iter, ndiv, ttype' ); // eslint-disable-line max-len
			assert.deepStrictEqual( [ o.dmin[ 0 ], o.sigma[ 0 ], o.desig[ 0 ], o.qmax[ 0 ], o.dmin1[ 0 ], o.dmin2[ 0 ], o.dn[ 0 ], o.dn1[ 0 ], o.dn2[ 0 ], o.g[ 0 ], o.tau[ 0 ] ], [ tc.dmin, tc.sigma, tc.desig, tc.qmax, tc.dmin1, tc.dmin2, tc.dn, tc.dn1, tc.dn2, tc.g, tc.tau ], tc.name + ' dmin, sigma, desig, qmax, dmin1, dmin2, dn, dn1, dn2, g, tau (stride ' + stride + ')' ); // eslint-disable-line max-len
			for ( j = 0; j < 24; j++ ) {
				assert.ok( Object.is( z[ o.offset + ( j * stride ) ], tc.z[ j ] ), tc.name + ' z[' + j + '] (stride ' + stride + '): expected ' + tc.z[ j ] + ', got ' + z[ o.offset + ( j * stride ) ] ); // eslint-disable-line max-len
			}
		}
	}
});

test( 'dlasq3: nan_q1_tau_zero (q(1) = NaN, DMIN = 0: TAU = 0, DLASQ5 gives DMIN = NaN, and the step goes through DLASQ6)', function t() {
	const tc = nan_q1_tau_zero;
	const z = qdBoth( [ NaN, 3.0, 2.0, 1.0 ], [ 0.5, 0.3, 0.2, 0.0 ] );
	const zz = new Float64Array( 24 );
	const o = {
		'n0': new Int32Array( [ 3 ] ),
		'pp': new Int32Array( [ 0 ] ),
		'dmin': new Float64Array( [ 0.0 ] ),
		'sigma': new Float64Array( [ 0.5 ] ),
		'desig': new Float64Array( [ 0.0 ] ),
		'qmax': new Float64Array( [ 4.0 ] ),
		'nfail': new Int32Array( 1 ),
		'iter': new Int32Array( 1 ),
		'ndiv': new Int32Array( 1 ),
		'ttype': new Int32Array( 1 ),
		'dmin1': new Float64Array( [ 1.0 ] ),
		'dmin2': new Float64Array( [ 2.0 ] ),
		'dn': new Float64Array( [ 1.0 ] ),
		'dn1': new Float64Array( [ 2.0 ] ),
		'dn2': new Float64Array( [ 3.0 ] ),
		'g': new Float64Array( 1 ),
		'tau': new Float64Array( 1 )
	};
	let reals;
	let i;
	zz.set( z );
	dlasq3( 0, o.n0, zz, 1, 0, o.pp, o.dmin, o.sigma, o.desig, o.qmax, o.nfail, o.iter, o.ndiv, true, o.ttype, o.dmin1, o.dmin2, o.dn, o.dn1, o.dn2, o.g, o.tau ); // eslint-disable-line max-len
	assert.deepStrictEqual( [ o.n0[ 0 ], o.pp[ 0 ], o.nfail[ 0 ], o.iter[ 0 ], o.ndiv[ 0 ], o.ttype[ 0 ] ], [ tc.n0 - 1, tc.pp, tc.nfail, tc.iter, tc.ndiv, tc.ttype ], 'n0, pp, nfail, iter, ndiv, ttype' ); // eslint-disable-line max-len
	reals = [ o.dmin[ 0 ], o.sigma[ 0 ], o.desig[ 0 ], o.qmax[ 0 ], o.dmin1[ 0 ], o.dmin2[ 0 ], o.dn[ 0 ], o.dn1[ 0 ], o.dn2[ 0 ], o.g[ 0 ], o.tau[ 0 ] ]; // eslint-disable-line max-len
	for ( i = 0; i < 11; i++ ) {
		if ( tc.reals_nan[ i ] === 1 ) {
			assert.ok( Number.isNaN( reals[ i ] ), 'reals[' + i + '] is NaN, got ' + reals[ i ] ); // eslint-disable-line max-len
		} else {
			assert.ok( Object.is( reals[ i ], tc.reals[ i ] ), 'reals[' + i + ']: expected ' + tc.reals[ i ] + ', got ' + reals[ i ] ); // eslint-disable-line max-len
		}
	}
	for ( i = 0; i < 24; i++ ) {
		if ( tc.z_nan[ i ] === 1 ) {
			assert.ok( Number.isNaN( zz[ i ] ), 'z[' + i + '] is NaN, got ' + zz[ i ] );
		} else {
			assert.ok( Object.is( zz[ i ], tc.z[ i ] ), 'z[' + i + ']: expected ' + tc.z[ i ] + ', got ' + zz[ i ] ); // eslint-disable-line max-len
		}
	}
});
