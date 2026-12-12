/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ztptri from './../lib/strided.js';

// FIXTURES //

import upper_nonunit_3 from './fixtures/upper_nonunit_3.json' with { type: 'json' };
import lower_nonunit_3 from './fixtures/lower_nonunit_3.json' with { type: 'json' };
import upper_unit_3 from './fixtures/upper_unit_3.json' with { type: 'json' };
import lower_unit_3 from './fixtures/lower_unit_3.json' with { type: 'json' };
import n0 from './fixtures/n0.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import upper_nonunit_4 from './fixtures/upper_nonunit_4.json' with { type: 'json' };
import lower_nonunit_4 from './fixtures/lower_nonunit_4.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import singular_lower from './fixtures/singular_lower.json' with { type: 'json' };
import upper_unit_real_4 from './fixtures/upper_unit_real_4.json' with { type: 'json' };
import lower_unit_real_4 from './fixtures/lower_unit_real_4.json' with { type: 'json' };

// FUNCTIONS //

/**
* Converts a Float64Array to an array.
*
* @private
* @param {Float64Array} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	let i;

	const out = [];
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

/**
* Asserts that two arrays are element-wise approximately equal.
*
* @private
* @param {Array} actual - actual value
* @param {Array} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertArrayClose( actual, expected, tol, msg ) {
	let relErr, i;

	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		relErr = Math.abs( actual[ i ] - expected[ i ] ) / ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ); // eslint-disable-line max-len
		assert.ok( relErr <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Creates a Complex128Array from interleaved real/imaginary doubles.
*
* @private
* @param {Array} arr - interleaved real/imaginary values
* @returns {Complex128Array} complex array
*/
function c128( arr ) {
	return new Complex128Array( new Float64Array( arr ) );
}

// TESTS //

test( 'ztptri is a function', function t() {
	assert.equal( typeof ztptri, 'function' );
});

test( 'ztptri: upper, non-unit (3x3)', function t() {

	const tc = upper_nonunit_3;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 4.0, 1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] );
	const info = ztptri( 'upper', 'non-unit', 3, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 12 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: lower, non-unit (3x3)', function t() {

	const tc = lower_nonunit_3;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 6.0, 2.0 ] );
	const info = ztptri( 'lower', 'non-unit', 3, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 12 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: upper, unit (3x3)', function t() {

	const tc = upper_unit_3;
	const ap = c128( [ 99.0, 99.0, 1.0, 2.0, 99.0, 99.0, 3.0, 0.0, 5.0, -1.0, 99.0, 99.0 ] ); // eslint-disable-line max-len
	const info = ztptri( 'upper', 'unit', 3, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 12 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: lower, unit (3x3)', function t() {

	const tc = lower_unit_3;
	const ap = c128( [ 99.0, 99.0, 1.0, 2.0, 3.0, 0.0, 99.0, 99.0, 5.0, -1.0, 99.0, 99.0 ] ); // eslint-disable-line max-len
	const info = ztptri( 'lower', 'unit', 3, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 12 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: n0', function t() {

	const tc = n0;
	const ap = c128( [ 99.0, 99.0 ] );
	const info = ztptri( 'upper', 'non-unit', 0, ap, 1, 0 );
	assert.strictEqual( info, tc.info );
	// Quick return leaves AP untouched (the fixture records only info):
	assert.deepStrictEqual( toArray( new Float64Array( ap.buffer ) ), [ 99.0, 99.0 ] );
});

test( 'ztptri: N=1 edge case', function t() {

	const tc = n1;
	const ap = c128( [ 3.0, 4.0 ] );
	const info = ztptri( 'upper', 'non-unit', 1, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 2 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: upper, non-unit (4x4)', function t() {

	const tc = upper_nonunit_4;
	const ap = c128([
		1.0,
		1.0,
		2.0,
		0.0,
		5.0,
		1.0,
		3.0,
		1.0,
		6.0,
		0.0,
		8.0,
		2.0,
		4.0,
		2.0,
		7.0,
		3.0,
		9.0,
		1.0,
		10.0,
		0.0
	]);
	const info = ztptri( 'upper', 'non-unit', 4, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 20 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: lower, non-unit (4x4)', function t() {

	const tc = lower_nonunit_4;
	const ap = c128([
		1.0,
		1.0,
		2.0,
		0.0,
		3.0,
		1.0,
		4.0,
		2.0,
		5.0,
		1.0,
		6.0,
		0.0,
		7.0,
		3.0,
		8.0,
		2.0,
		9.0,
		1.0,
		10.0,
		0.0
	]);
	const info = ztptri( 'lower', 'non-unit', 4, ap, 1, 0 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 20 ) );
	assertArrayClose( av, tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: singular_upper', function t() {

	const tc = singular_upper;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 0.0, 0.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] );
	const info = ztptri( 'upper', 'non-unit', 3, ap, 1, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'ztptri: singular_lower', function t() {

	const tc = singular_lower;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 0.0, 0.0 ] );
	const info = ztptri( 'lower', 'non-unit', 3, ap, 1, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'ztptri: works with non-zero offset', function t() {

	const tc = upper_nonunit_3;
	const ap = c128( [ 99.0, 99.0, 77.0, 77.0, 2.0, 1.0, 1.0, 2.0, 4.0, 1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] ); // eslint-disable-line max-len
	const info = ztptri( 'upper', 'non-unit', 3, ap, 1, 2 );
	assert.equal( info, 0 );
	const av = toArray( new Float64Array( ap.buffer, ap.byteOffset, 16 ) );
	assert.equal( av[ 0 ], 99.0 );
	assert.equal( av[ 1 ], 99.0 );
	assert.equal( av[ 2 ], 77.0 );
	assert.equal( av[ 3 ], 77.0 );
	assertArrayClose( av.slice( 4 ), tc.ap, 1e-14, 'ap' );
});

test( 'ztptri: unit diagonal, real entries stored as complex: matches the reference bit for bit, zero signs included (upper and lower)', function t() {
	let info;
	let av;
	let ap;
	let tc;
	let i;
	let k;
	// The reference's AJJ = -ONE is ( -1, -0 ); a ( -1, +0 ) flips the sign of zero imaginary parts:
	for ( k = 0; k < 2; k++ ) {
		tc = ( k === 0 ) ? upper_unit_real_4 : lower_unit_real_4;
		ap = new Complex128Array( tc.ap_in );
		info = ztptri( ( k === 0 ) ? 'upper' : 'lower', 'unit', 4, ap, 1, 0 );
		assert.equal( info, tc.info );
		av = new Float64Array( ap.buffer );
		for ( i = 0; i < tc.ap.length; i++ ) {
			assert.ok( Object.is( av[ i ], tc.ap[ i ] ), tc.name + ' ap[' + i + ']: expected ' + tc.ap[ i ] + ', got ' + av[ i ] );
		}
	}
});
