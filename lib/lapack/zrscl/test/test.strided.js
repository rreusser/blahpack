/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';
import { reinterpret } from '../../../util.js';
import zrscl from './../lib/strided.js';

// FIXTURES //

import real_scalar from './fixtures/real_scalar.json' with { type: 'json' };
import imag_scalar from './fixtures/imag_scalar.json' with { type: 'json' };
import general_complex from './fixtures/general_complex.json' with { type: 'json' };
import n_zero from './fixtures/n_zero.json' with { type: 'json' };
import n_one from './fixtures/n_one.json' with { type: 'json' };
import stride_2 from './fixtures/stride_2.json' with { type: 'json' };
import imag_moderate from './fixtures/imag_moderate.json' with { type: 'json' };
import imag_very_large from './fixtures/imag_very_large.json' with { type: 'json' };
import general_large from './fixtures/general_large.json' with { type: 'json' };
import identity from './fixtures/identity.json' with { type: 'json' };
import div_by_i from './fixtures/div_by_i.json' with { type: 'json' };
import div_by_neg_i from './fixtures/div_by_neg_i.json' with { type: 'json' };
import neg_real_scalar from './fixtures/neg_real_scalar.json' with { type: 'json' };
import general_safmax_not_ov from './fixtures/general_safmax_not_ov.json' with { type: 'json' };
import general_overflow_absr_lt_absi from './fixtures/general_overflow_absr_lt_absi.json' with { type: 'json' };
import general_overflow_absr_ge_absi from './fixtures/general_overflow_absr_ge_absi.json' with { type: 'json' };
import imag_small_finite from './fixtures/imag_small_finite.json' with { type: 'json' };
import general_inf from './fixtures/general_inf.json' with { type: 'json' };

// FUNCTIONS //

/**
* Asserts that two numbers are approximately equal.
*
* @private
* @param {number} actual - actual value
* @param {number} expected - expected value
* @param {number} tol - tolerance
* @param {string} msg - assertion message
*/
function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) ); // eslint-disable-line max-len
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual + ' (relErr=' + relErr + ')' ); // eslint-disable-line max-len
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
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i++ ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Converts a Complex128Array to a plain array of doubles.
*
* @private
* @param {Complex128Array} arr - complex array
* @returns {Array} plain array
*/
function toArray( arr ) {
	const view = reinterpret( arr, 0 );
	const out = [];
	let i;
	for ( i = 0; i < view.length; i++ ) {
		out.push( view[ i ] );
	}
	return out;
}

// TESTS //

test( 'zrscl: main export is a function', function t() {
	assert.strictEqual( typeof zrscl, 'function' );
});

test( 'zrscl: purely real scalar a=(2,0) delegates to zdrscl', function t() {
	const tc = real_scalar;
	const x = new Complex128Array( [ 2.0, 4.0, 6.0, 8.0, 10.0, 12.0 ] );
	zrscl( 3, new Complex128( 2.0, 0.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: purely imaginary scalar a=(0,2)', function t() {
	const tc = imag_scalar;
	const x = new Complex128Array( [ 2.0, 4.0, 6.0, 8.0, 10.0, 12.0 ] );
	zrscl( 3, new Complex128( 0.0, 2.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: general complex scalar a=(3,4)', function t() {
	const tc = general_complex;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
	zrscl( 3, new Complex128( 3.0, 4.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: N=0 quick return', function t() {
	const tc = n_zero;
	const x = new Complex128Array( [ 99.0, 88.0 ] );
	zrscl( 0, new Complex128( 1.0, 1.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: N=1', function t() {
	const tc = n_one;
	const x = new Complex128Array( [ 4.0, -6.0 ] );
	zrscl( 1, new Complex128( 2.0, 1.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: non-unit stride (incx=2)', function t() {
	const tc = stride_2;
	const x = new Complex128Array( [ 1.0, 2.0, 99.0, 99.0, 3.0, 4.0, 99.0, 99.0 ] ); // eslint-disable-line max-len
	zrscl( 2, new Complex128( 2.0, 3.0 ), x, 2, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: purely imaginary, moderate |AI| (normal path)', function t() {
	const tc = imag_moderate;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 0.0, 1.0e300 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: purely imaginary, truly large |AI| > SAFMAX', function t() {
	const tc = imag_very_large;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 0.0, 1.0e308 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: purely imaginary, small |AI| < SAFMIN', function t() {

	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 0.0, 1.0e-310 ), x, 1, 0 );
	const view = reinterpret( x, 0 );
	assert.strictEqual( view[ 0 ], Infinity );
	assert.strictEqual( view[ 1 ], -Infinity );
	assert.strictEqual( view[ 2 ], Infinity );
	assert.strictEqual( view[ 3 ], -Infinity );
});

test( 'zrscl: general complex, very small components', function t() {

	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 1.0e-310, 1.0e-310 ), x, 1, 0 );
	const view = reinterpret( x, 0 );
	assert.strictEqual( view[ 0 ], Infinity );
	assert.strictEqual( view[ 1 ], Infinity );
	assert.strictEqual( view[ 2 ], Infinity );
	assert.strictEqual( view[ 3 ], Infinity );
});

test( 'zrscl: general complex, very large components', function t() {
	const tc = general_large;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 1.0e300, 1.0e300 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: identity scalar a=(1,0)', function t() {
	const tc = identity;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 ] );
	zrscl( 3, new Complex128( 1.0, 0.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: divide by i gives x * (-i)', function t() {
	const tc = div_by_i;
	const x = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	zrscl( 2, new Complex128( 0.0, 1.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: divide by -i gives x * i', function t() {
	const tc = div_by_neg_i;
	const x = new Complex128Array( [ 1.0, 0.0, 0.0, 1.0 ] );
	zrscl( 2, new Complex128( 0.0, -1.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: negative real scalar a=(-3,0)', function t() {
	const tc = neg_real_scalar;
	const x = new Complex128Array( [ 6.0, 9.0, -3.0, 12.0 ] );
	zrscl( 2, new Complex128( -3.0, 0.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: general complex, UR/UI > SAFMAX but <= OV (SAFMAX/UR scaling)', function t() { // eslint-disable-line max-len
	const tc = general_safmax_not_ov;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 3.0e307, 3.0e307 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: general complex overflow, absr < absi (UR/UI overflow from large AI)', function t() { // eslint-disable-line max-len
	const tc = general_overflow_absr_lt_absi;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 1.0, 1.0e200 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: general complex overflow, absr >= absi (UR/UI overflow from large AR)', function t() { // eslint-disable-line max-len
	const tc = general_overflow_absr_ge_absi;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 2, new Complex128( 1.0e200, 1.0 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: purely imaginary |AI| > SAFMAX after a call that leaves a nonzero real scale', function t() { // eslint-disable-line max-len
	const tc = imag_very_large;
	const w = new Complex128Array( [ 1.0, 2.0 ] );
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0 ] );
	zrscl( 1, new Complex128( 3.0, 4.0 ), w, 1, 0 );
	zrscl( 2, new Complex128( 0.0, 1.0e308 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-10, 'x' );
});

test( 'zrscl: purely imaginary |AI| < SAFMIN (finite result) after a call that leaves a nonzero real scale', function t() { // eslint-disable-line max-len
	const tc = imag_small_finite;
	const w = new Complex128Array( [ 1.0, 2.0 ] );
	const x = new Complex128Array( [ 1.0e-300, 2.0e-300, 3.0e-300, -4.0e-300 ] ); // eslint-disable-line max-len
	zrscl( 1, new Complex128( 3.0, 4.0 ), w, 1, 0 );
	zrscl( 2, new Complex128( 0.0, 1.0e-310 ), x, 1, 0 );
	assertArrayClose( toArray( x ), tc.x, 1e-14, 'x' );
});

test( 'zrscl: general complex, AR infinite (ABSR > OV branch)', function t() {
	const tc = general_inf;
	const w = new Complex128Array( [ 1.0, 2.0 ] );
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, -4.0, 5.0, 6.0 ] );
	let i;
	zrscl( 1, new Complex128( 3.0, 4.0 ), w, 1, 0 );
	zrscl( 3, new Complex128( Infinity, 1.0 ), x, 1, 0 );
	const view = toArray( x );
	for ( i = 0; i < tc.x.length; i++ ) {
		assert.ok( Object.is( view[ i ], tc.x[ i ] ), 'x[' + i + ']: expected ' + tc.x[ i ] + ', got ' + view[ i ] ); // eslint-disable-line max-len
	}
});
