/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zbdsqr from './../lib/strided.js';

// FIXTURES //

import upper_4x4_values_only from './fixtures/upper_4x4_values_only.json' with { type: 'json' };
import upper_3x3_with_vt from './fixtures/upper_3x3_with_vt.json' with { type: 'json' };
import upper_3x3_with_vt_and_u from './fixtures/upper_3x3_with_vt_and_u.json' with { type: 'json' };
import lower_3x3_values_only from './fixtures/lower_3x3_values_only.json' with { type: 'json' };
import lower_3x3_with_u from './fixtures/lower_3x3_with_u.json' with { type: 'json' };
import n_1 from './fixtures/n_1.json' with { type: 'json' };
import n_0 from './fixtures/n_0.json' with { type: 'json' };
import upper_2x2_with_vectors from './fixtures/upper_2x2_with_vectors.json' with { type: 'json' };
import n_1_neg_with_vt from './fixtures/n_1_neg_with_vt.json' with { type: 'json' };
import upper_3x3_with_c from './fixtures/upper_3x3_with_c.json' with { type: 'json' };
import upper_4x4_idir2 from './fixtures/upper_4x4_idir2.json' with { type: 'json' };
import upper_3x3_zero_shift from './fixtures/upper_3x3_zero_shift.json' with { type: 'json' };
import lower_3x3_with_c from './fixtures/lower_3x3_with_c.json' with { type: 'json' };
import upper_3x3_idir2_with_vectors from './fixtures/upper_3x3_idir2_with_vectors.json' with { type: 'json' };
import upper_3x3_negative_d from './fixtures/upper_3x3_negative_d.json' with { type: 'json' };
import iteration_limit_negative_split from './fixtures/iteration_limit_negative_split.json' with { type: 'json' };
import iteration_limit_unsorted_lower from './fixtures/iteration_limit_unsorted_lower.json' with { type: 'json' };
import nan_e_split_converges from './fixtures/nan_e_split_converges.json' with { type: 'json' };
import zero_shift_tie from './fixtures/zero_shift_tie.json' with { type: 'json' };
import nearly_diagonal from './fixtures/nearly_diagonal.json' with { type: 'json' };
import lower_3x3_with_vt_and_u from './fixtures/lower_3x3_with_vt_and_u.json' with { type: 'json' };
import lower_3x3_all_vectors from './fixtures/lower_3x3_all_vectors.json' with { type: 'json' };
import upper_3x3_zero_d from './fixtures/upper_3x3_zero_d.json' with { type: 'json' };
import upper_3x3_zero_shift_all_vecs from './fixtures/upper_3x3_zero_shift_all_vecs.json' with { type: 'json' };
import upper_4x4_idir2_all_vecs from './fixtures/upper_4x4_idir2_all_vecs.json' with { type: 'json' };
import upper_4x4_idir1_zero_shift_all_vecs from './fixtures/upper_4x4_idir1_zero_shift_all_vecs.json' with { type: 'json' };
import upper_3x3_near_zero_shift from './fixtures/upper_3x3_near_zero_shift.json' with { type: 'json' };
import n_1_negzero from './fixtures/n_1_negzero.json' with { type: 'json' };
import upper_2x2_negzero_with_vt from './fixtures/upper_2x2_negzero_with_vt.json' with { type: 'json' };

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

/**
* Creates a complex identity matrix of size n as Complex128Array.
* Column-major: stride1 = 1 (row stride in complex elements), stride2 = n.
*/
function complexIdentity( n ) {
	const out = new Complex128Array( n * n );
	const buf = reinterpret( out, 0 );
	let i;
	for ( i = 0; i < n; i++ ) {
		// Element (i,i): real part at offset 2*(i*1 + i*n) = 2*(i + i*n)
		buf[ 2 * ( i + i * n ) ] = 1.0;
	}
	return out;
}

/**
* Asserts that an array matches a fixture whose NaN entries were printed as 0 and flagged in a mask: NaN exactly where flagged, every other entry equal. The sign of a zero is not compared: in the default mode a real-by-complex product may give a zero part the other sign (CONVENTIONS C6).
*
* @private
* @param {Float64Array} actual - actual values
* @param {Array} values - fixture values (NaN printed as 0)
* @param {Array} mask - fixture mask (1 where the reference value is NaN)
* @param {string} msg - assertion message
*/
function assertMasked( actual, values, mask, msg ) {
	let i;
	assert.equal( actual.length, values.length, msg + ': length mismatch' );
	for ( i = 0; i < values.length; i++ ) {
		if ( mask[ i ] === 1 ) {
			assert.ok( Number.isNaN( actual[ i ] ), msg + '[' + i + '] is NaN, got ' + actual[ i ] );
		} else {
			assert.equal( actual[ i ], values[ i ], msg + '[' + i + ']' );
		}
	}
}

/**
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i++ ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'zbdsqr: upper_4x4_values_only', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_4x4_values_only;
	const d = new Float64Array( [ 4.0, 3.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 1.0, 1.0, 1.0 ] );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 4, 0, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
});

test( 'zbdsqr: upper_3x3_with_vt', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_with_vt;
	const d = new Float64Array( [ 3.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 0.5, 0.5 ] );
	const vt = complexIdentity( 3 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
});

test( 'zbdsqr: upper_3x3_with_vt_and_u', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_with_vt_and_u;
	const d = new Float64Array( [ 5.0, 3.0, 1.0 ] );
	const e = new Float64Array( [ 2.0, 1.0 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
});

test( 'zbdsqr: lower_3x3_values_only', function t() {

	const rwork = new Float64Array( 40 );
	const tc = lower_3x3_values_only;
	const d = new Float64Array( [ 4.0, 3.0, 2.0 ] );
	const e = new Float64Array( [ 1.5, 0.5 ] );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'lower', 3, 0, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
});

test( 'zbdsqr: lower_3x3_with_u', function t() {

	const rwork = new Float64Array( 40 );
	const tc = lower_3x3_with_u;
	const d = new Float64Array( [ 4.0, 3.0, 2.0 ] );
	const e = new Float64Array( [ 1.5, 0.5 ] );
	const vt = new Complex128Array( 0 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'lower', 3, 0, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
});

test( 'zbdsqr: n_1', function t() {

	const rwork = new Float64Array( 10 );
	const tc = n_1;
	const d = new Float64Array( [ -5.0 ] );
	const e = new Float64Array( 0 );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 1, 0, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
});

test( 'zbdsqr: n_0', function t() {

	const rwork = new Float64Array( 10 );
	const tc = n_0;
	const d = new Float64Array( 0 );
	const e = new Float64Array( 0 );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 0, 0, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
});

test( 'zbdsqr: upper_2x2_with_vectors', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_2x2_with_vectors;
	const d = new Float64Array( [ 3.0, 1.0 ] );
	const e = new Float64Array( [ 2.0 ] );
	const vt = complexIdentity( 2 );
	const u = complexIdentity( 2 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 2, 2, 2, 0, d, 1, 0, e, 1, 0, vt, 1, 2, 0, u, 1, 2, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
});

test( 'zbdsqr: n_1_neg_with_vt', function t() {

	const rwork = new Float64Array( 10 );
	const tc = n_1_neg_with_vt;
	const d = new Float64Array( [ -3.0 ] );
	const e = new Float64Array( 0 );
	const vt = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 1, 2, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
});

test( 'zbdsqr: upper_3x3_with_c', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_with_c;
	const d = new Float64Array( [ 4.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 1.0, 0.5 ] );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0,
		1.0,
		1.0,   // column 0: 3 complex elements
		2.0,
		0.0,
		0.0,
		2.0,
		2.0,
		2.0    // column 1: 3 complex elements
	]);
	const info = zbdsqr( 'upper', 3, 0, 0, 2, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 3, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( c, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zbdsqr: upper_4x4_idir2', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_4x4_idir2;
	const d = new Float64Array( [ 0.5, 1.0, 2.0, 4.0 ] );
	const e = new Float64Array( [ 0.1, 0.1, 0.1 ] );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 4, 0, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
});

test( 'zbdsqr: upper_3x3_zero_shift', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_zero_shift;
	const d = new Float64Array( [ 1.0, 1e-15, 1.0 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-13, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-13, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-13, 'u' );
});

test( 'zbdsqr: lower_3x3_with_c', function t() {

	const rwork = new Float64Array( 40 );
	const tc = lower_3x3_with_c;
	const d = new Float64Array( [ 3.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 0.5, 0.5 ] );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array([
		1.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		0.0,
		1.0,
		0.0,
		0.0,
		0.0
	]);
	const info = zbdsqr( 'lower', 3, 0, 0, 2, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 3, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( c, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zbdsqr: upper_3x3_idir2_with_vectors', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_idir2_with_vectors;
	const d = new Float64Array( [ 0.1, 0.5, 3.0 ] );
	const e = new Float64Array( [ 0.2, 0.3 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
});

test( 'zbdsqr: upper_3x3_negative_d', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_negative_d;
	const d = new Float64Array( [ -3.0, 2.0, -1.0 ] );
	const e = new Float64Array( [ 0.5, 0.5 ] );
	const vt = complexIdentity( 3 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
});

test( 'zbdsqr: nearly_diagonal', function t() {

	const rwork = new Float64Array( 40 );
	const tc = nearly_diagonal;
	const d = new Float64Array( [ 5.0, 3.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 1e-16, 1e-16, 1e-16 ] );
	const vt = new Complex128Array( 0 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 4, 0, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
});

test( 'zbdsqr: lower_3x3_with_vt_and_u', function t() {

	const rwork = new Float64Array( 40 );
	const tc = lower_3x3_with_vt_and_u;
	const d = new Float64Array( [ 3.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 0.5, 0.5 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'lower', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
});

test( 'zbdsqr: lower_3x3_all_vectors (VT, U, and C)', function t() {

	const rwork = new Float64Array( 40 );
	const tc = lower_3x3_all_vectors;
	const d = new Float64Array( [ 4.0, 2.0, 1.0 ] );
	const e = new Float64Array( [ 1.0, 0.5 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0,
		1.0,
		1.0,
		2.0,
		0.0,
		0.0,
		2.0,
		2.0,
		2.0
	]);
	const info = zbdsqr( 'lower', 3, 3, 3, 2, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 3, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
	assertArrayClose( toArray( reinterpret( c, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zbdsqr: upper_3x3_zero_d (sminoa=0 path)', function t() {

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_zero_d;
	const d = new Float64Array( [ 2.0, 0.0, 3.0 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-13, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-13, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-13, 'u' );
});

test( 'zbdsqr: upper_3x3_zero_shift_all_vecs (zero shift with NCC > 0)', function t() { // eslint-disable-line max-len

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_zero_shift_all_vecs;
	const d = new Float64Array( [ 1e-15, 1.0, 1.0 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0,
		1.0,
		1.0,
		2.0,
		0.0,
		0.0,
		2.0,
		2.0,
		2.0
	]);
	const info = zbdsqr( 'upper', 3, 3, 3, 2, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 3, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-13, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-13, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-13, 'u' );
	assertArrayClose( toArray( reinterpret( c, 0 ) ), tc.c, 1e-13, 'c' );
});

test( 'zbdsqr: upper_4x4_idir2_all_vecs (idir=2 with NCC > 0)', function t() {

	const rwork = new Float64Array( 80 );
	const tc = upper_4x4_idir2_all_vecs;
	const d = new Float64Array( [ 0.5, 1.0, 2.0, 4.0 ] );
	const e = new Float64Array( [ 0.1, 0.1, 0.1 ] );
	const n = 4;
	const vt = complexIdentity( n );
	const u = complexIdentity( n );
	const c = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0,
		1.0,
		1.0,
		0.5,
		0.5,
		2.0,
		0.0,
		0.0,
		2.0,
		2.0,
		2.0,
		1.0,
		0.0
	]);
	const info = zbdsqr( 'upper', n, n, n, 2, d, 1, 0, e, 1, 0, vt, 1, n, 0, u, 1, n, 0, c, 1, n, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-14, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-14, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-14, 'u' );
	assertArrayClose( toArray( reinterpret( c, 0 ) ), tc.c, 1e-14, 'c' );
});

test( 'zbdsqr: upper_4x4_idir1_zero_shift_all_vecs (idir=1 zero shift + NCC)', function t() { // eslint-disable-line max-len

	const rwork = new Float64Array( 80 );
	const n = 4;
	const tc = upper_4x4_idir1_zero_shift_all_vecs;
	const d = new Float64Array( [ 10.0, 1e-15, 5.0, 1.0 ] );
	const e = new Float64Array( [ 0.1, 0.1, 0.1 ] );
	const vt = complexIdentity( n );
	const u = complexIdentity( n );
	const c = new Complex128Array([
		1.0,
		0.0,
		0.0,
		1.0,
		1.0,
		1.0,
		0.5,
		0.5,
		2.0,
		0.0,
		0.0,
		2.0,
		2.0,
		2.0,
		1.0,
		0.0
	]);
	const info = zbdsqr( 'upper', n, n, n, 2, d, 1, 0, e, 1, 0, vt, 1, n, 0, u, 1, n, 0, c, 1, n, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-13, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-13, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-13, 'u' );
	assertArrayClose( toArray( reinterpret( c, 0 ) ), tc.c, 1e-13, 'c' );
});

test( 'zbdsqr: upper_3x3_near_zero_shift (shift negligible vs sll)', function t() { // eslint-disable-line max-len

	const rwork = new Float64Array( 40 );
	const tc = upper_3x3_near_zero_shift;
	const d = new Float64Array( [ 1e8, 1.0, 1.0 ] );
	const e = new Float64Array( [ 0.5, 0.5 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0);
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( d, new Float64Array( tc.d ), 1e-10, 'd' );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 1e-10, 'vt' );
	assertArrayClose( toArray( reinterpret( u, 0 ) ), tc.u, 1e-10, 'u' );
});

test( 'zbdsqr: relative-criterion deflation (forward) leaves the split-off 2x2 block untouched', function t() { // eslint-disable-line max-len
	// B = [2 3 0; 0 2 1e-16; 0 0 1e-3]. idir=1 and |e(1)| <= tol*mu triggers the forward relative convergence test (Fortran DO 100 ... GO TO 60), so the next pass splits off the leading 2x2 block [2 3; 0 2] and solves it directly with DLASV2. Its singular values are exactly 4 and 1, with right singular vectors (1,2)/sqrt(5), (-2,1)/sqrt(5) and left singular vectors (2,1)/sqrt(5), (-1,2)/sqrt(5); DLASV2 reproduces these to within half an ulp, whereas an extra (spurious) shifted QR sweep on the block perturbs them by 1-2 ulps.
	const rwork = new Float64Array( 40 );
	const d = new Float64Array( [ 2.0, 2.0, 1e-3 ] );
	const e = new Float64Array( [ 3.0, 1e-16 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const a = 1.0 / Math.sqrt( 5.0 );
	const b = 2.0 / Math.sqrt( 5.0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const V = reinterpret( vt, 0 );
	const W = reinterpret( u, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepEqual( toArray( d ), [ 4.0, 1.0, 1e-3 ] );

	// Real parts of rows 0,1 of VT (column-major, LDVT=3) over columns 0,1:
	assertArrayClose( [ V[ 0 ], V[ 6 ], V[ 2 ], V[ 8 ] ], [ a, b, -b, a ], 5e-17, 'vt' ); // eslint-disable-line max-len

	// Real parts of columns 0,1 of U over rows 0,1:
	assertArrayClose( [ W[ 0 ], W[ 2 ], W[ 6 ], W[ 8 ] ], [ b, a, -a, b ], 5e-17, 'u' ); // eslint-disable-line max-len
	assert.deepEqual( [ V[ 16 ], W[ 16 ] ], [ 1.0, 1.0 ] );
	assert.ok( toArray( V ).every( ( x, i ) => i % 2 === 0 || x === 0.0 ), 'vt imaginary parts' ); // eslint-disable-line max-len
	assert.ok( toArray( W ).every( ( x, i ) => i % 2 === 0 || x === 0.0 ), 'u imaginary parts' ); // eslint-disable-line max-len
});

test( 'zbdsqr: relative-criterion deflation (backward) leaves the split-off 2x2 block untouched', function t() { // eslint-disable-line max-len
	// Mirror image: B = [1e-3 1e-16 0; 0 2 3; 0 0 2]. idir=2 and |e(0)| <= tol*mu triggers the backward relative convergence test (Fortran DO 110 ... GO TO 60); the trailing 2x2 block [2 3; 0 2] must then be solved directly by DLASV2 (see the forward test above).
	const rwork = new Float64Array( 40 );
	const d = new Float64Array( [ 1e-3, 2.0, 2.0 ] );
	const e = new Float64Array( [ 1e-16, 3.0 ] );
	const vt = complexIdentity( 3 );
	const u = complexIdentity( 3 );
	const c = new Complex128Array( 0 );
	const a = 1.0 / Math.sqrt( 5.0 );
	const b = 2.0 / Math.sqrt( 5.0 );
	const info = zbdsqr( 'upper', 3, 3, 3, 0, d, 1, 0, e, 1, 0, vt, 1, 3, 0, u, 1, 3, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	const V = reinterpret( vt, 0 );
	const W = reinterpret( u, 0 );
	assert.equal( info, 0, 'info' );
	assert.deepEqual( toArray( d ), [ 4.0, 1.0, 1e-3 ] );

	// Real parts of rows 0,1 of VT over columns 1,2:
	assertArrayClose( [ V[ 6 ], V[ 12 ], V[ 8 ], V[ 14 ] ], [ a, b, -b, a ], 5e-17, 'vt' ); // eslint-disable-line max-len

	// Real parts of columns 0,1 of U over rows 1,2:
	assertArrayClose( [ W[ 2 ], W[ 4 ], W[ 8 ], W[ 10 ] ], [ b, a, -a, b ], 5e-17, 'u' ); // eslint-disable-line max-len
	assert.deepEqual( [ V[ 4 ], W[ 12 ] ], [ 1.0, 1.0 ] );
});

test( 'zbdsqr: n_1_negzero (LAPACK 3.12.1 resets a -0 singular value to +0)', function t() {
	const rwork = new Float64Array( 10 );
	const tc = n_1_negzero;
	const d = new Float64Array( [ -0.0 ] );
	const e = new Float64Array( 0 );
	const vt = new Complex128Array( [ 1.0, 2.0 ] );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 1, 1, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 1, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.ok( Object.is( d[ 0 ], 0.0 ), 'd[0] is +0, got ' + d[ 0 ] );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 0.0, 'vt' );
});

test( 'zbdsqr: upper_2x2_negzero_with_vt (LAPACK 3.12.1 resets a -0 singular value to +0)', function t() { // eslint-disable-line max-len
	const rwork = new Float64Array( 10 );
	const tc = upper_2x2_negzero_with_vt;
	const d = new Float64Array( [ 2.0, -0.0 ] );
	const e = new Float64Array( [ 0.0 ] );
	const vt = complexIdentity( 2 );
	const u = new Complex128Array( 0 );
	const c = new Complex128Array( 0 );
	const info = zbdsqr( 'upper', 2, 2, 0, 0, d, 1, 0, e, 1, 0, vt, 1, 2, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertArrayClose( toArray( d ), tc.d, 0.0, 'd' );
	assert.ok( Object.is( d[ 1 ], 0.0 ), 'd[1] is +0, got ' + d[ 1 ] );
	assertArrayClose( toArray( reinterpret( vt, 0 ) ), tc.vt, 0.0, 'vt' );
});

test( 'zbdsqr: iteration_limit_negative_split (ticket 0052: on the iteration limit, return D unsorted, signs as they are)', function t() { // eslint-disable-line max-len
	const tc = iteration_limit_negative_split;
	const n = 4;
	const rwork = new Float64Array( 4 * n );
	const d = new Float64Array( [ -1.5, NaN, 0.5, 1.5 ] );
	const e = new Float64Array( [ 0.0, 0.5, 0.5 ] );
	const vt = complexIdentity( n );
	const u = complexIdentity( n );
	const c = new Complex128Array( 1 );
	const info = zbdsqr( 'upper', n, n, n, 0, d, 1, 0, e, 1, 0, vt, 1, n, 0, u, 1, n, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.equal( d[ 0 ], -1.5, 'd[0] keeps its sign' );
	assertMasked( d, tc.d, tc.d_nan, 'd' );
	assertMasked( e, tc.e, tc.e_nan, 'e' );
	assertMasked( reinterpret( vt, 0 ), tc.vt, tc.vt_nan, 'vt' );
	assertMasked( reinterpret( u, 0 ), tc.u, tc.u_nan, 'u' );
});

test( 'zbdsqr: iteration_limit_unsorted_lower (ticket 0052: the converged tail stays unsorted)', function t() {
	const tc = iteration_limit_unsorted_lower;
	const n = 5;
	const rwork = new Float64Array( 4 * n );
	const d = new Float64Array( [ -1.5, -0.5, 0.5, 1.5, 2.5 ] );
	const e = new Float64Array( [ 0.5, -Infinity, 0.0, 0.5 ] );
	const vt = complexIdentity( n );
	const u = complexIdentity( n );
	const c = new Complex128Array( 1 );
	const info = zbdsqr( 'lower', n, n, n, 0, d, 1, 0, e, 1, 0, vt, 1, n, 0, u, 1, n, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assert.ok( d[ 3 ] > d[ 4 ], 'd[3:5] is not sorted ascending' );
	assertMasked( d, tc.d, tc.d_nan, 'd' );
	assertMasked( e, tc.e, tc.e_nan, 'e' );
	assertMasked( reinterpret( vt, 0 ), tc.vt, tc.vt_nan, 'vt' );
	assertMasked( reinterpret( u, 0 ), tc.u, tc.u_nan, 'u' );
});

test( 'zbdsqr: nan_e_split_converges (ticket 0058: MAX ignores NaN, so the zero E(1) still splits; this input used to loop forever)', function t() { // eslint-disable-line max-len
	const tc = nan_e_split_converges;
	const n = 3;
	const rwork = new Float64Array( 4 * n );
	const d = new Float64Array( [ -1.0, 2.0, 3.0 ] );
	const e = new Float64Array( [ 0.0, NaN ] );
	const vt = complexIdentity( n );
	const u = new Complex128Array( 1 );
	const c = new Complex128Array( 1 );
	const info = zbdsqr( 'upper', n, n, 0, 0, d, 1, 0, e, 1, 0, vt, 1, n, 0, u, 1, 1, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertMasked( d, tc.d, tc.d_nan, 'd' );
	assertMasked( e, tc.e, tc.e_nan, 'e' );
	assertMasked( reinterpret( vt, 0 ), tc.vt, tc.vt_nan, 'vt' );
});

test( 'zbdsqr: zero_shift_tie (N*TOL*(SMIN/SMAX) equal to EPS takes the zero shift)', function t() {
	const tc = zero_shift_tie;
	const n = 3;
	const rwork = new Float64Array( 4 * n );
	const d = new Float64Array( [ 1.0, 1.0, 0.010131559020711015 ] );
	const e = new Float64Array( [ 1.0, 1.0 ] );
	const vt = complexIdentity( n );
	const u = complexIdentity( n );
	const c = new Complex128Array( 1 );
	const info = zbdsqr( 'upper', n, n, n, 0, d, 1, 0, e, 1, 0, vt, 1, n, 0, u, 1, n, 0, c, 1, 1, 0, rwork, 1, 0 ); // eslint-disable-line max-len
	assert.equal( info, tc.info, 'info' );
	assertMasked( d, tc.d, tc.d_nan, 'd' );
	assertMasked( e, tc.e, tc.e_nan, 'e' );
	assertMasked( reinterpret( vt, 0 ), tc.vt, tc.vt_nan, 'vt' );
	assertMasked( reinterpret( u, 0 ), tc.u, tc.u_nan, 'u' );
});
