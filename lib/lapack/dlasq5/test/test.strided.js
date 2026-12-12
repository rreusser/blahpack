/* eslint-disable no-restricted-syntax */

import test from 'node:test';
import assert from 'node:assert/strict';
import dlasq5 from './../lib/index.js';
import quick_return from './fixtures/quick_return.json' with { type: 'json' };
import tau_zero_n3_ieee_pp0 from './fixtures/tau_zero_n3_ieee_pp0.json' with { type: 'json' };
import tau_zero_non_ieee_negq1_pp0 from './fixtures/tau_zero_non_ieee_negq1_pp0.json' with { type: 'json' };
import non_ieee_full_pp1 from './fixtures/non_ieee_full_pp1.json' with { type: 'json' };


// FUNCTIONS //

const EPS = 2.220446049250313e-16;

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

test( 'dlasq5: main export is a function', function t() {
	assert.strictEqual( typeof dlasq5, 'function' );
});

test( 'dlasq5: attached to the main export is an `strided` method', function t() { // eslint-disable-line max-len
	assert.strictEqual( typeof dlasq5.strided, 'function' );
});

test( 'dlasq5.strided: quick return when n0 - i0 - 1 <= 0 leaves the outputs as they were, as the reference does', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( [ -999.0 ] );
	const dmin1 = new Float64Array( [ -999.0 ] );
	const dmin2 = new Float64Array( [ -999.0 ] );
	const dn = new Float64Array( [ -999.0 ] );
	const dnm1 = new Float64Array( [ -999.0 ] );
	const dnm2 = new Float64Array( [ -999.0 ] );

	const z = new Float64Array( [ 1.0, 0.5, 1.0, 0.5 ] );
	dlasq5.strided( 0, 1, z, 1, 0, 0, new Float64Array( [ 0.1 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assert.equal( dmin[ 0 ], quick_return.dmin, 'dmin' );
	assert.equal( dn[ 0 ], quick_return.dn, 'dn' );
	assert.deepStrictEqual( [ dmin1[ 0 ], dmin2[ 0 ], dnm1[ 0 ], dnm2[ 0 ] ], [ -999.0, -999.0, -999.0, -999.0 ], 'dmin1, dmin2, dnm1, dnm2' ); // eslint-disable-line max-len
	assert.deepStrictEqual( Array.from( z ), [ 1.0, 0.5, 1.0, 0.5 ], 'z' );
});

test( 'dlasq5.strided: basic IEEE pp=0 (n=5, tau=0.1, sigma=1.0)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 7.9, 4.0, 1.51898734177215178, 3.0, 4.38101265822784747, 3.0, 1.36954637388038170, 2.0, 2.53045362611961888, 2.0, 3.95186060585300103, 5.0, 5.94813939414699888, 5.0, 0.840598995531279369, 1.0, 0.0594010044687205696, 1.0, 1.36954637388038170 ]; // eslint-disable-line max-len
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
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.1 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.0594010044687205696, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.530453626119618660, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.530453626119618660, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0594010044687205696, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 0.948139394146998660, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.530453626119618660, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: basic IEEE pp=1 (n=5, tau=0.1, sigma=1.0)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 1.89999999999999991, 1.0, 0.263157894736842091, 1.0, 0.636842105263157876, 0.5, 0.235537190082644621, 0.5, 0.264462809917355324, 0.3, 0.226875000000000049, 0.3, 0.0731249999999999956, 0.2, 0.0, 0.2, -0.100000000000000006, 0.0, 0.235537190082644621, 0.0 ]; // eslint-disable-line max-len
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
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.1 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], -0.126875000000000016, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], -0.126875000000000016, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], -0.0355371900826446444, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], -0.100000000000000006, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], -0.126875000000000016, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], -0.0355371900826446444, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: tau=0 IEEE pp=0 (n=5, sigma=1.0)', function t() {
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
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.200000000000000011, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.666666666666666630, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.666666666666666630, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.200000000000000011, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 1.25, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.666666666666666630, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: non-IEEE pp=0 (n=5, tau=0.1, sigma=1.0)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 7.9, 4.0, 1.51898734177215156, 3.0, 4.38101265822784747, 3.0, 1.36954637388038170, 2.0, 2.53045362611961888, 2.0, 3.95186060585300103, 5.0, 5.94813939414699888, 5.0, 0.840598995531279369, 1.0, 0.0594010044687205696, 1.0, 1.36954637388038170 ]; // eslint-disable-line max-len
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
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.1 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.0594010044687205696, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.530453626119618660, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.530453626119618660, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0594010044687205696, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 0.948139394146998660, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.530453626119618660, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=0 (n=5, sigma=1.0)', function t() {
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
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.200000000000000011, 1e-12, 'dmin' );
	assertApprox( dn[ 0 ], 0.200000000000000011, 1e-12, 'dn' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=1 (n=5, sigma=1.0)', function t() {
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
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.0500000000000000028, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.0999999999999999917, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 0.0500000000000000028, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.0999999999999999917, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: n=4, IEEE pp=0', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 7.8, 4.0, 1.53846153846153855, 3.0, 4.26153846153846150, 3.0, 1.40794223826714804, 2.0, 2.39205776173285178, 2.0, 4.18050105644431103, 5.0, 0.619498943555689685, 5.0, 1.53846153846153855 ]; // eslint-disable-line max-len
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
	dlasq5.strided( 0, 3, z, 1, 0, 0, new Float64Array( [ 0.2 ] ), 0.5, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.392057761732851950, 1e-12, 'dmin' );
	assertApprox( dn[ 0 ], 0.619498943555689685, 1e-12, 'dn' );
});

test( 'dlasq5.strided: non-IEEE pp=1 (n=5, tau=0.1, sigma=1.0)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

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
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.1 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.0355371900826446235, 1e-12, 'dmin' );
	assertApprox( dmin2[ 0 ], -0.0355371900826446235, 1e-12, 'dmin2' );
	assertApprox( dnm2[ 0 ], -0.0355371900826446235, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: tau=0 IEEE pp=1 (n=5, sigma=1.0)', function t() {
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
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dmin1[ 0 ], 0.0500000000000000028, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.0999999999999999917, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 0.0500000000000000028, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.0999999999999999917, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: n=3, IEEE pp=0 (minimal)', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const expected_z = [ 4.0, 7.9, 4.0, 1.51898734177215156, 3.0, 4.38101265822784747, 3.0, 1.36954637388038170, 2.0, 0.530453626119618660, 2.0, 3.0 ]; // eslint-disable-line max-len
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
	dlasq5.strided( 0, 2, z, 1, 0, 0, new Float64Array( [ 0.1 ] ), 0.5, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertArrayApprox( z, expected_z, 1e-12, 'z' );
	assertApprox( dmin[ 0 ], 0.530453626119618660, 1e-12, 'dmin' );
	assertApprox( dn[ 0 ], 0.530453626119618660, 1e-12, 'dn' );
	assertApprox( dnm1[ 0 ], 1.38101265822784791, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 3.89999999999999991, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: non-IEEE pp=0, d<0 early return in main loop', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.5,
		1.0,
		0.5,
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
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 1.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.5, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], -0.5, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.0, 1e-14, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 0.0, 1e-14, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.0, 1e-14, 'dnm2' );
});

test( 'dlasq5.strided: non-IEEE pp=1, d<0 early return in main loop', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.5,
		1.0,
		0.5,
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
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 1.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -1.0, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], -1.0, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.0, 1e-14, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 0.0, 1e-14, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.0, 1e-14, 'dnm2' );
});

test( 'dlasq5.strided: non-IEEE pp=0, dnm1<0 in unrolled step (n=3)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.6,
		1.0,
		0.6,
		1.0,
		3.0,
		0.1,
		3.0,
		0.1,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	dlasq5.strided( 0, 2, z, 1, 0, 0, new Float64Array( [ 0.5 ] ), 0.5, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.07142857142857151, 1e-12, 'dmin' );
	assertApprox( dmin1[ 0 ], -0.07142857142857151, 1e-12, 'dmin1' );
	assertApprox( dmin2[ 0 ], 0.09999999999999998, 1e-12, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], -0.07142857142857151, 1e-12, 'dnm1' );
	assertApprox( dnm2[ 0 ], 0.09999999999999998, 1e-12, 'dnm2' );
});

test( 'dlasq5.strided: tau=0 IEEE pp=0, d<dthresh clamping', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		0.0,
		0.1,
		0.0
	]);
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1e15, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: tau=0 IEEE pp=1, d<dthresh clamping', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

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
		0.01,
		0.01,
		0.01,
		0.01,
		0.0,
		0.01,
		0.0
	]);
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.0 ] ), 1e15, dmin, dmin1, dmin2, dn, dnm1, dnm2, true, EPS );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=0, d<dthresh clamping', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		1.0,
		0.1,
		0.0,
		0.1,
		0.0
	]);
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1e15, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=1, d<dthresh clamping', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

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
		0.01,
		0.01,
		0.01,
		0.01,
		0.0,
		0.01,
		0.0
	]);
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.0 ] ), 1e15, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], 0.0, 1e-14, 'dmin' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=0, d<0 guard (negative Z)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		-0.1,
		1.0,
		-0.1,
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
	dlasq5.strided( 0, 4, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.1, 1e-12, 'dmin' );
	assertApprox( dmin2[ 0 ], 0.0, 1e-14, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=1, d<0 guard (negative Z)', function t() { // eslint-disable-line max-len
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		1.0,
		-0.1,
		1.0,
		-0.1,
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
	dlasq5.strided( 0, 4, z, 1, 0, 1, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.1, 1e-12, 'dmin' );
	assertApprox( dmin2[ 0 ], 0.0, 1e-14, 'dmin2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=0, dnm2<0 guard', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		-0.1,
		1.0,
		-0.1,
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
	dlasq5.strided( 0, 2, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.1, 1e-12, 'dmin' );
	assertApprox( dnm2[ 0 ], -0.1, 1e-12, 'dnm2' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
	assertApprox( dnm1[ 0 ], 0.0, 1e-14, 'dnm1' );
});

test( 'dlasq5.strided: tau=0 non-IEEE pp=0, dnm1<0 guard', function t() {
	const dmin = new Float64Array( 1 );
	const dmin1 = new Float64Array( 1 );
	const dmin2 = new Float64Array( 1 );
	const dn = new Float64Array( 1 );
	const dnm1 = new Float64Array( 1 );
	const dnm2 = new Float64Array( 1 );

	const z = new Float64Array([
		0.1,
		1.0,
		0.1,
		1.0,
		-0.5,
		0.5,
		-0.5,
		0.5,
		2.0,
		0.0,
		2.0,
		0.0
	]);
	dlasq5.strided( 0, 2, z, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1.0, dmin, dmin1, dmin2, dn, dnm1, dnm2, false, EPS );
	assertApprox( dmin[ 0 ], -0.25, 1e-12, 'dmin' );
	assertApprox( dnm2[ 0 ], 0.1, 1e-12, 'dnm2' );
	assertApprox( dnm1[ 0 ], -0.25, 1e-12, 'dnm1' );
	assertApprox( dn[ 0 ], 0.0, 1e-14, 'dn' );
});

test( 'dlasq5.strided: the tau = 0 set-up (EMIN, DMIN1) and a full non-IEEE pp=1 sweep match the reference exactly, at any stride and offset', function t() {
	const cases = [ tau_zero_n3_ieee_pp0, tau_zero_non_ieee_negq1_pp0, non_ieee_full_pp1 ];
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
			z = new Float64Array( 3 + ( 20 * Math.abs( stride ) ) );
			z.fill( NaN );
			// An early return leaves the outputs it has not reached as they were (the reference case starts them at -999)...
			out = [ -999.0, -999.0, -999.0, -999.0, -999.0, -999.0 ].map( toArray );
			strided( tc.zin, z, stride, 3 );
			dlasq5.strided( 0, tc.n0 - 1, z, stride, ( stride < 0 ) ? 3 + ( 19 * Math.abs( stride ) ) : 3, tc.pp, new Float64Array( [ tc.tau ] ), tc.sigma, out[ 0 ], out[ 1 ], out[ 2 ], out[ 3 ], out[ 4 ], out[ 5 ], tc.ieee === 1, EPS ); // eslint-disable-line max-len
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
		const o = ( stride < 0 ) ? offset + ( 19 * -stride ) : offset;
		for ( j = 0; j < 20; j++ ) {
			res.push( src[ o + ( j * stride ) ] );
		}
		return res;
	}
});

test( 'dlasq5.strided: tau is in/out: a shift below eps*(sigma+tau)/2 is set to zero in place (and the sweep is the tau = 0 one), a larger one and a quick return leave it as it was', function t() { // eslint-disable-line max-len
	const qe = [ 4.0, 4.0, 1.0, 1.0, 3.0, 3.0, 0.5, 0.5, 2.0, 2.0, 0.3, 0.3, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.2, 0.2 ];
	const outs = [ 0, 1, 2, 3, 4, 5 ].map( function alloc() {
		return new Float64Array( 1 );
	});
	const ref = [ 0, 1, 2, 3, 4, 5 ].map( function alloc() {
		return new Float64Array( 1 );
	});
	let tau;
	let zr;
	let z;

	// 1e-17 < EPS*(1+1e-17)/2: zeroed; the outputs are those of an explicit tau = 0 call
	tau = new Float64Array( [ 1e-17 ] );
	z = new Float64Array( qe );
	dlasq5.strided( 0, 4, z, 1, 0, 0, tau, 1.0, outs[ 0 ], outs[ 1 ], outs[ 2 ], outs[ 3 ], outs[ 4 ], outs[ 5 ], true, EPS ); // eslint-disable-line max-len
	assert.ok( tau[ 0 ] === 0.0 && !Object.is( tau[ 0 ], -0.0 ), 'tau set to +0' );
	zr = new Float64Array( qe );
	dlasq5.strided( 0, 4, zr, 1, 0, 0, new Float64Array( [ 0.0 ] ), 1.0, ref[ 0 ], ref[ 1 ], ref[ 2 ], ref[ 3 ], ref[ 4 ], ref[ 5 ], true, EPS ); // eslint-disable-line max-len
	assert.deepStrictEqual( Array.from( z ), Array.from( zr ), 'z as for tau = 0' );
	assert.deepStrictEqual( outs.map( function get( a ) {
		return a[ 0 ];
	}), ref.map( function get( a ) {
		return a[ 0 ];
	}), 'outputs as for tau = 0' );

	// The same in the non-IEEE, pp = 1 path
	tau = new Float64Array( [ 1e-17 ] );
	z = new Float64Array( qe );
	dlasq5.strided( 0, 4, z, 1, 0, 1, tau, 1.0, outs[ 0 ], outs[ 1 ], outs[ 2 ], outs[ 3 ], outs[ 4 ], outs[ 5 ], false, EPS ); // eslint-disable-line max-len
	assert.strictEqual( tau[ 0 ], 0.0, 'tau zeroed (non-IEEE, pp = 1)' );

	// tau = EPS*sigma: not below EPS*(sigma+tau)/2, so it is kept
	tau = new Float64Array( [ EPS ] );
	z = new Float64Array( qe );
	dlasq5.strided( 0, 4, z, 1, 0, 0, tau, 1.0, outs[ 0 ], outs[ 1 ], outs[ 2 ], outs[ 3 ], outs[ 4 ], outs[ 5 ], true, EPS ); // eslint-disable-line max-len
	assert.strictEqual( tau[ 0 ], EPS, 'tau kept' );

	// tau = 2^-53 with sigma = 1 - 2^-53: dthresh/2 = EPS*fl(sigma+tau)/2 = 2^-53 equals tau exactly, which is not below it, so it is kept
	tau = new Float64Array( [ Math.pow( 2.0, -53 ) ] );
	z = new Float64Array( qe );
	dlasq5.strided( 0, 4, z, 1, 0, 0, tau, 1.0 - Math.pow( 2.0, -53 ), outs[ 0 ], outs[ 1 ], outs[ 2 ], outs[ 3 ], outs[ 4 ], outs[ 5 ], true, EPS ); // eslint-disable-line max-len
	assert.strictEqual( tau[ 0 ], Math.pow( 2.0, -53 ), 'tau equal to dthresh/2 kept' );

	// Quick return (n0 - i0 - 1 <= 0): tau untouched even when tiny
	tau = new Float64Array( [ 1e-17 ] );
	z = new Float64Array( qe );
	dlasq5.strided( 0, 1, z, 1, 0, 0, tau, 1.0, outs[ 0 ], outs[ 1 ], outs[ 2 ], outs[ 3 ], outs[ 4 ], outs[ 5 ], true, EPS ); // eslint-disable-line max-len
	assert.strictEqual( tau[ 0 ], 1e-17, 'tau untouched on quick return' );
});

test( 'dlasq5: the standard interface passes a zeroed tau back as well', function t() {
	const tau = new Float64Array( [ 1e-17 ] );
	const outs = [ 0, 1, 2, 3, 4, 5 ].map( function alloc() {
		return new Float64Array( 1 );
	});
	const z = new Float64Array( [ 4.0, 4.0, 1.0, 1.0, 3.0, 3.0, 0.5, 0.5, 2.0, 2.0, 0.3, 0.3, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.2, 0.2 ] ); // eslint-disable-line max-len
	dlasq5( 0, 4, z, 1, 0, tau, 1.0, outs[ 0 ], outs[ 1 ], outs[ 2 ], outs[ 3 ], outs[ 4 ], outs[ 5 ], true, EPS ); // eslint-disable-line max-len
	assert.strictEqual( tau[ 0 ], 0.0, 'tau zeroed' );
});
