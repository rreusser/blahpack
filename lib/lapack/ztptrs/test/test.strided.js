/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import ztptrs from './../lib/strided.js';

// FIXTURES //

import upper_no_trans from './fixtures/upper_no_trans.json' with { type: 'json' };
import lower_no_trans from './fixtures/lower_no_trans.json' with { type: 'json' };
import upper_conj_trans from './fixtures/upper_conj_trans.json' with { type: 'json' };
import lower_conj_trans from './fixtures/lower_conj_trans.json' with { type: 'json' };
import upper_unit_diag from './fixtures/upper_unit_diag.json' with { type: 'json' };
import lower_unit_diag from './fixtures/lower_unit_diag.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import multi_rhs from './fixtures/multi_rhs.json' with { type: 'json' };
import lower_4x4 from './fixtures/lower_4x4.json' with { type: 'json' };
import upper_unit_conj_trans from './fixtures/upper_unit_conj_trans.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import singular_upper from './fixtures/singular_upper.json' with { type: 'json' };
import singular_lower from './fixtures/singular_lower.json' with { type: 'json' };
import singular_lower_last from './fixtures/singular_lower_last.json' with { type: 'json' };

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

test( 'ztptrs is a function', function t() {
	assert.equal( typeof ztptrs, 'function' );
});

test( 'ztptrs: upper, no-transpose, non-unit (3x3)', function t() {

	const tc = upper_no_trans;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 4.0, 1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: lower, no-transpose, non-unit (3x3)', function t() {

	const tc = lower_no_trans;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const info = ztptrs( 'lower', 'no-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: upper, conjugate-transpose, non-unit (3x3)', function t() {

	const tc = upper_conj_trans;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 4.0, 1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const info = ztptrs( 'upper', 'conjugate-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: lower, conjugate-transpose, non-unit (3x3)', function t() {

	const tc = lower_conj_trans;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const info = ztptrs( 'lower', 'conjugate-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: upper, unit diagonal, no-transpose (3x3)', function t() {

	const tc = upper_unit_diag;
	const ap = c128( [ 1.0, 0.0, 2.0, 1.0, 1.0, 0.0, 3.0, -1.0, 4.0, 2.0, 1.0, 0.0 ] );
	const b = c128( [ 10.0, 5.0, 5.0, -2.0, 1.0, 1.0 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'unit', 3, 1, ap, 1, 0, b, 1, 3, 0 );
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: lower, unit diagonal, no-transpose (3x3)', function t() {

	const tc = lower_unit_diag;
	const ap = c128( [ 1.0, 0.0, 2.0, 1.0, 3.0, -1.0, 1.0, 0.0, 4.0, 2.0, 1.0, 0.0 ] );
	const b = c128( [ 10.0, 5.0, 5.0, -2.0, 1.0, 1.0 ] );
	const info = ztptrs( 'lower', 'no-transpose', 'unit', 3, 1, ap, 1, 0, b, 1, 3, 0 );
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: n_zero (N=0 quick return)', function t() {

	const tc = n_zero;
	const ap = c128( [ 1.0, 0.0 ] );
	const b = c128( [ 1.0, 0.0 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'non-unit', 0, 1, ap, 1, 0, b, 1, 1, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info );
});

test( 'ztptrs: N=1 edge case', function t() {

	const tc = n_one;
	const ap = c128( [ 5.0, 2.0 ] );
	const b = c128( [ 15.0, 1.0 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'non-unit', 1, 1, ap, 1, 0, b, 1, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 2 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: singular_upper (zero diagonal at position 2)', function t() {

	const tc = singular_upper;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 0.0, 0.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info );
});

test( 'ztptrs: singular_lower (zero diagonal at position 1)', function t() {

	const tc = singular_lower;
	const ap = c128( [ 0.0, 0.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const info = ztptrs( 'lower', 'no-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info );
});

test( 'ztptrs: singular_lower_last (zero diagonal at last position)', function t() {

	const tc = singular_lower_last;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 0.0, 0.0 ] );
	const b = c128( [ 1.0, 0.0, 1.0, 0.0, 1.0, 0.0 ] );
	const info = ztptrs( 'lower', 'no-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info );
});

test( 'ztptrs: multiple RHS (NRHS=2), upper, no-transpose', function t() {

	const tc = multi_rhs;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 4.0, 1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5, 4.0, 0.0, 5.0, -2.0, 6.0, 1.0 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'non-unit', 3, 2, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 12 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: lower, no-transpose, non-unit (4x4)', function t() {

	const tc = lower_4x4;
	const ap = c128([
		3.0,
		1.0,
		1.0,
		2.0,
		4.0,
		-1.0,
		2.0,
		0.0,
		2.0,
		1.0,
		1.0,
		0.0,
		3.0,
		-1.0,
		5.0,
		2.0,
		1.0,
		1.0,
		4.0,
		0.0
	]);
	const b = c128( [ 10.0, 5.0, 20.0, -3.0, 30.0, 1.0, 40.0, -10.0 ] );
	const info = ztptrs( 'lower', 'no-transpose', 'non-unit', 4, 1, ap, 1, 0, b, 1, 4, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 8 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: upper, unit diagonal, conjugate-transpose (3x3)', function t() {

	const tc = upper_unit_conj_trans;
	const ap = c128( [ 1.0, 0.0, 2.0, 1.0, 1.0, 0.0, 3.0, -1.0, 4.0, 2.0, 1.0, 0.0 ] );
	const b = c128( [ 10.0, 5.0, 5.0, -2.0, 1.0, 1.0 ] );
	const info = ztptrs( 'upper', 'conjugate-transpose', 'unit', 3, 1, ap, 1, 0, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: works with non-zero AP offset', function t() {

	const tc = upper_no_trans;
	const ap = c128( [ 99.0, 99.0, 77.0, 77.0, 2.0, 1.0, 1.0, 2.0, 4.0, 1.0, 3.0, 0.0, 5.0, -1.0, 6.0, 2.0 ] ); // eslint-disable-line max-len
	const b = c128( [ 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const info = ztptrs( 'upper', 'no-transpose', 'non-unit', 3, 1, ap, 1, 2, b, 1, 3, 0 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = toArray( new Float64Array( b.buffer, b.byteOffset, 6 ) );
	assertArrayClose( bv, tc.x, 1e-14, 'x' );
});

test( 'ztptrs: works with non-zero B offset', function t() {

	const tc = lower_no_trans;
	const ap = c128( [ 2.0, 1.0, 1.0, 2.0, 3.0, 0.0, 4.0, 1.0, 5.0, -1.0, 6.0, 2.0 ] );
	const b = c128( [ 99.0, 99.0, 77.0, 77.0, 1.0, 1.0, 2.0, -1.0, 3.0, 0.5 ] );
	const info = ztptrs( 'lower', 'no-transpose', 'non-unit', 3, 1, ap, 1, 0, b, 1, 3, 2 ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	const bv = new Float64Array( b.buffer, b.byteOffset, 10 );
	assert.equal( bv[ 0 ], 99.0 );
	assert.equal( bv[ 1 ], 99.0 );
	assert.equal( bv[ 2 ], 77.0 );
	assert.equal( bv[ 3 ], 77.0 );
	assertArrayClose( toArray( bv ).slice( 4 ), tc.x, 1e-14, 'x' );
});
