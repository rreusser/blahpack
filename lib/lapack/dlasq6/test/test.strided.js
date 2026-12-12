/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dlasq6 from './../lib/index.js';
import quick_return from './fixtures/quick_return.json' with { type: 'json' };
import zero_chain_pp0 from './fixtures/zero_chain_pp0.json' with { type: 'json' };
import tie_loop_a_pp0 from './fixtures/tie_loop_a_pp0.json' with { type: 'json' };
import tie_loop_b_pp0 from './fixtures/tie_loop_b_pp0.json' with { type: 'json' };
import tie_step1_a_pp0 from './fixtures/tie_step1_a_pp0.json' with { type: 'json' };
import tie_step1_b_pp0 from './fixtures/tie_step1_b_pp0.json' with { type: 'json' };
import tie_step2_a_pp0 from './fixtures/tie_step2_a_pp0.json' with { type: 'json' };
import tie_step2_b_pp0 from './fixtures/tie_step2_b_pp0.json' with { type: 'json' };
import zero_loop_pp1 from './fixtures/zero_loop_pp1.json' with { type: 'json' };
import tie_loop_a_pp1 from './fixtures/tie_loop_a_pp1.json' with { type: 'json' };
import tie_loop_b_pp1 from './fixtures/tie_loop_b_pp1.json' with { type: 'json' };


// FUNCTIONS //

/**
* AssertApprox.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertApprox( actual, expected, tol, msg ) {
	if ( expected === 0.0 ) {
		assert.ok( Math.abs( actual ) <= tol, msg + ': got ' + actual + ', expected ' + expected ); // eslint-disable-line max-len
	} else {
		const rel = Math.abs( ( actual - expected ) / expected );
		assert.ok( rel <= tol, msg + ': got ' + actual + ', expected ' + expected + ' (rel=' + rel + ')' ); // eslint-disable-line max-len
	}
}

/**
* AssertArrayApprox.
*
* @private
* @param {*} actual - actual value
* @param {*} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayApprox( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertApprox( actual[i], expected[i], tol, msg + '[' + i + ']' );
	}
}


// TESTS //

test( 'dlasq6: main export is a function', function t() {
	assert.strictEqual( typeof dlasq6, 'function' );
});

test( 'dlasq6: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof dlasq6.strided, 'function' );
});

test( 'dlasq6.strided: quick return when n0 - i0 - 1 <= 0 leaves the outputs as they were, as the reference does', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( [ -999.0 ] );
	const dmin1 = new Float64Array( [ -999.0 ] );
	const dmin2 = new Float64Array( [ -999.0 ] );
	const dn = new Float64Array( [ -999.0 ] );
	const dnm1 = new Float64Array( [ -999.0 ] );
	const dnm2 = new Float64Array( [ -999.0 ] );

	const z = new Float64Array( [ 1.0, 0.5, 1.0, 0.5 ] );
	dlasq6.strided( 0, 1, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assert.equal( dmin[ 0 ], quick_return.dmin, 'dmin' );
	assert.equal( dn[ 0 ], quick_return.dn, 'dn' );
	assert.deepStrictEqual( [ dmin1[ 0 ], dmin2[ 0 ], dnm1[ 0 ], dnm2[ 0 ] ], [ -999.0, -999.0, -999.0, -999.0 ], 'dmin1, dmin2, dnm1, dnm2' ); // eslint-disable-line max-len
	assert.deepStrictEqual( Array.from( z ), [ 1.0, 0.5, 1.0, 0.5 ], 'z' );
});

test( 'dlasq6.strided: basic pp=0 (n=5)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 8.0, 4.0, 1.5, 3.0, 4.5, 3.0, 1.33333333333333326, 2.0, 2.66666666666666652, 2.0, 3.75, 5.0, 6.25, 5.0, 0.800000000000000044, 1.0, 0.200000000000000011, 1.0, 1.33333333333333326 ]; // eslint-disable-line max-len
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
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.200000000000000011, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.666666666666666630, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.666666666666666630, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.200000000000000011, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 1.25, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.666666666666666630, 1e-12, 'dnm2' );
});

test( 'dlasq6.strided: basic pp=1 (n=5)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 2.0, 1.0, 0.25, 1.0, 0.75, 0.5, 0.199999999999999983, 0.5, 0.399999999999999967, 0.3, 0.150000000000000022, 0.3, 0.25, 0.2, 0.0, 0.2, 0.0, 0.0, 0.199999999999999983, 0.0 ]; // eslint-disable-line max-len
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
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 1, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.0500000000000000097, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.0999999999999999917, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 0.0500000000000000097, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.0999999999999999917, 1e-12, 'dnm2' );
});

test( 'dlasq6.strided: n=4, pp=0', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 8.0, 4.0, 1.5, 3.0, 4.5, 3.0, 1.33333333333333326, 2.0, 2.66666666666666652, 2.0, 3.75, 5.0, 1.25, 5.0, 1.5 ]; // eslint-disable-line max-len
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
		0.2,
		5.0,
		0.2
	]);
	dlasq6.strided( 0, 3, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.666666666666666630, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.666666666666666630, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 1.5, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 1.25, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 0.666666666666666630, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 1.5, 1e-12, 'dnm2' );
});

test( 'dlasq6.strided: n=3, pp=0 (minimal)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 8.0, 4.0, 1.5, 3.0, 4.5, 3.0, 1.33333333333333326, 2.0, 0.666666666666666630, 2.0, 3.0 ]; // eslint-disable-line max-len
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
		0.3
	]);
	dlasq6.strided( 0, 2, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.666666666666666630, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 1.5, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 4.0, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.666666666666666630, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 1.5, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 4.0, 1e-12, 'dnm2' );
});

test( 'dlasq6.strided: zero element pp=0 (n=5)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 8.0, 4.0, 1.5, 3.0, 4.5, 3.0, 1.33333333333333326, 2.0, 2.66666666666666652, 2.0, 3.75, 5.0, 6.25, 5.0, 0.800000000000000044, 1.0, 0.200000000000000011, 1.0, 1.33333333333333326 ]; // eslint-disable-line max-len
	const z = new Float64Array([
		4.0,
		0.0,
		4.0,
		0.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		5.0,
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.200000000000000011, 1e-12, 'dmin' );
	assertApprox( dn[ 0 ], 0.200000000000000011, 1e-12, 'dn' );
});

test( 'dlasq6.strided: larger values pp=0 (n=5)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 10.0, 20.0, 10.0, 4.0, 8.0, 12.0, 8.0, 4.0, 6.0, 8.0, 6.0, 3.0, 4.0, 5.0, 4.0, 1.6, 2.0, 0.4, 2.0, 4.0 ]; // eslint-disable-line max-len
	const z = new Float64Array([
		10.0,
		2.0,
		10.0,
		2.0,
		8.0,
		1.5,
		8.0,
		1.5,
		6.0,
		1.0,
		6.0,
		1.0,
		4.0,
		0.5,
		4.0,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.4, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 1.0, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 2.0, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.4, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 1.0, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 2.0, 1e-12, 'dnm2' );
});

test( 'dlasq6.strided: very small values pp=0 (unsafe computation branch)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 1e-300, 2e-300, 1e-300, 5e-301, 1e-300, 1.5e-300, 1e-300, 6.66666666666666683e-301, 1e-300, 1.33333333333333337e-300, 1e-300, 7.5e-301, 1e-300, 1.25e-300, 1e-300, 8.00000000000000053e-301, 1e-300, 2.00000000000000013e-301, 1e-300, 5e-301 ]; // eslint-disable-line max-len
	const z = new Float64Array([
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		1e-300,
		0.0,
		1e-300,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-10, 'z' );
	assertApprox( dmin[ 0 ], 2.00000000000000013e-301, 1e-10, 'dmin' );
	assertApprox( dn[ 0 ], 2.00000000000000013e-301, 1e-10, 'dn' );
});

test( 'dlasq6.strided: zero denominator in unrolled step (n=3)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 8.0, 4.0, 1.5, 3.0, 4.5, 3.0, 0.0, 0.0, 0.0, 0.0, 3.0 ];
	const z = new Float64Array([
		4.0,
		1.0,
		4.0,
		1.0,
		3.0,
		0.5,
		3.0,
		0.5,
		0.0,
		0.0,
		0.0,
		0.0
	]);
	dlasq6.strided( 0, 2, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dmin1[ 0 ], 1.5, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 4.0, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 1.5, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 4.0, 1e-12, 'dnm2' );
});

test( 'dlasq6.strided: pp=0 zero denominator in main loop', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.0,
		1.0,
		0.0,
		0.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		5.0,
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 0.25, 1e-12, 'dmin' );
	assertApprox( dn[ 0 ], 0.25, 1e-12, 'dn' );
});

test( 'dlasq6.strided: pp=1 zero denominator in main loop', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		1.0,
		0.0,
		1.0,
		0.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.3,
		2.0,
		0.3,
		5.0,
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 1, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq6.strided: pp=0 unsafe division branch (subnormal values)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		5e-324,
		0.0,
		5e-324,
		0.0,
		3.0,
		1.0,
		3.0,
		1.0,
		2.0,
		0.3,
		2.0,
		0.3,
		5.0,
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 5e-324, 1e-10, 'dmin' );
	assertApprox( dn[ 0 ], 0.2, 1e-12, 'dn' );
});

test( 'dlasq6.strided: pp=1 unsafe division branch (subnormal values)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		1.0,
		5e-324,
		1.0,
		0.0,
		3.0,
		1.0,
		3.0,
		1.0,
		2.0,
		0.3,
		2.0,
		0.3,
		5.0,
		0.2,
		5.0,
		0.2,
		1.0,
		0.0,
		1.0,
		0.0
	]);
	dlasq6.strided( 0, 4, z, 1, 0, 1, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq6.strided: unrolled step 1 zero denominator (n=3)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.0,
		1.0,
		0.0,
		0.0,
		3.0,
		0.5,
		3.0,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	dlasq6.strided( 0, 2, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 1.0, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 3.0, 1e-12, 'dmin1' );
	assertApprox( dnm2[ 0 ], 0.0, 1e-14, 'dnm2' );
	assertApprox( dnm1[ 0 ], 3.0, 1e-12, 'dnm1' );
	assertApprox( dn[ 0 ], 1.0, 1e-12, 'dn' );
});

test( 'dlasq6.strided: unrolled step 2 zero denominator (n=3)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.0,
		1.0,
		0.0,
		0.0,
		0.0,
		0.5,
		0.0,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	dlasq6.strided( 0, 2, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 2.0, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.0, 1e-14, 'dmin1' );
	assertApprox( dnm2[ 0 ], 0.0, 1e-14, 'dnm2' );
	assertApprox( dnm1[ 0 ], 0.0, 1e-14, 'dnm1' );
	assertApprox( dn[ 0 ], 2.0, 1e-12, 'dn' );
});

test( 'dlasq6.strided: unrolled unsafe division branch (n=3)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		5e-324,
		1.0,
		0.0,
		1.0,
		1.0,
		0.5,
		1.0,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	dlasq6.strided( 0, 2, z, 1, 0, 0, dmin, dmin1, dmin2, dn, dnm1, dnm2 );
	assertApprox( dmin[ 0 ], 5e-324, 1e-10, 'dmin' );
	assertApprox( dnm2[ 0 ], 5e-324, 1e-10, 'dnm2' );
	assertApprox( dn[ 0 ], 1.0, 1e-12, 'dn' );
});

test( 'dlasq6.strided: each step\'s zero branch and safe/unsafe tie (n0 = 3, 0-based) matches the reference exactly, at any stride and offset', function t() {
	const cases = [ zero_chain_pp0, tie_loop_a_pp0, tie_loop_b_pp0, tie_step1_a_pp0, tie_step1_b_pp0, tie_step2_a_pp0, tie_step2_b_pp0, zero_loop_pp1, tie_loop_a_pp1, tie_loop_b_pp1 ];
	const strides = [ 1, 2, -1 ];
	let stride;
	let tc;
	let out;
	let z;
	let k;
	let i;
	for ( k = 0; k < cases.length; k++ ) {
		tc = cases[ k ];
		for ( i = 0; i < strides.length; i++ ) {
			stride = strides[ i ];
			z = new Float64Array( 3 + ( 16 * Math.abs( stride ) ) );
			z.fill( NaN );
			out = [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ].map( toArray );
			strided( tc.zin, z, stride, 3 );
			dlasq6.strided( 0, 3, z, stride, ( stride < 0 ) ? 3 + ( 15 * Math.abs( stride ) ) : 3, tc.pp, out[ 0 ], out[ 1 ], out[ 2 ], out[ 3 ], out[ 4 ], out[ 5 ] ); // eslint-disable-line max-len
			assert.deepStrictEqual( unstrided( z, stride, 3 ), tc.z, tc.name + ' z (stride ' + stride + ')' ); // eslint-disable-line max-len
			assert.deepStrictEqual( out.map( first ), [ tc.dmin, tc.dmin1, tc.dmin2, tc.dn, tc.dnm1, tc.dnm2 ], tc.name + ' dmin, dmin1, dmin2, dn, dnm1, dnm2' ); // eslint-disable-line max-len
		}
	}

	function toArray( v ) {
		return new Float64Array( [ v ] );
	}

	function first( a ) {
		return a[ 0 ];
	}

	function strided( src, dst, stride, offset ) {
		let j;
		const o = ( stride < 0 ) ? offset + ( ( src.length - 1 ) * -stride ) : offset;
		for ( j = 0; j < src.length; j++ ) {
			dst[ o + ( j * stride ) ] = src[ j ];
		}
	}

	function unstrided( src, stride, offset ) {
		const res = [];
		let j;
		const o = ( stride < 0 ) ? offset + ( 15 * -stride ) : offset;
		for ( j = 0; j < 16; j++ ) {
			res.push( src[ o + ( j * stride ) ] );
		}
		return res;
	}
});
