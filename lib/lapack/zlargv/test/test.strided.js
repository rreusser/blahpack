/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlargv from './../lib/strided.js';
import { assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import basic from './fixtures/basic.json' with { type: 'json' };
import all_y_zero from './fixtures/all_y_zero.json' with { type: 'json' };
import all_x_zero from './fixtures/all_x_zero.json' with { type: 'json' };
import stride from './fixtures/stride.json' with { type: 'json' };
import imag_only_x from './fixtures/imag_only_x.json' with { type: 'json' };
import large_values from './fixtures/large_values.json' with { type: 'json' };
import small_values from './fixtures/small_values.json' with { type: 'json' };
import both_zero from './fixtures/both_zero.json' with { type: 'json' };
import f_small_vs_g from './fixtures/f_small_vs_g.json' with { type: 'json' };
import f_large_vs_g from './fixtures/f_large_vs_g.json' with { type: 'json' };
import negative_y from './fixtures/negative_y.json' with { type: 'json' };
import f_zero_g_complex from './fixtures/f_zero_g_complex.json' with { type: 'json' };
import f_small_abs1_gt_one from './fixtures/f_small_abs1_gt_one.json' with { type: 'json' };
import f_small_abs1_le_one from './fixtures/f_small_abs1_le_one.json' with { type: 'json' };
import very_large from './fixtures/very_large.json' with { type: 'json' };
import overflow_common_path from './fixtures/overflow_common_path.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };
import f2_equals_safmin from './fixtures/f2_equals_safmin.json' with { type: 'json' };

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
	for ( i = 0; i < expected.length; i += 1 ) {
		assertClose( actual[ i ], expected[ i ], tol, msg + '[' + i + ']' );
	}
}

/**
* Returns an array of values from a Float64Array as a regular array.
*
* @private
* @param {Float64Array} arr - input array
* @returns {Array} output array
*/
function toArray( arr ) {
	const out = [];
	let i;
	for ( i = 0; i < arr.length; i += 1 ) {
		out.push( arr[ i ] );
	}
	return out;
}

// TESTS //

test( 'zlargv is a function', function t() {
	assert.equal( typeof zlargv, 'function' );
});

test( 'zlargv: basic (mixed cases in one call)', function t() {

	const tc = basic;
	const x = new Complex128Array( [ 3.0, 1.0, 0.0, 0.0, 1.0, 2.0, 0.0, 1.0 ] );
	const y = new Complex128Array( [ 0.0, 0.0, 4.0, 0.0, 3.0, 1.0, 2.0, -1.0 ] );
	const c = new Float64Array( 4 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 4, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: n=0 (no-op)', function t() {

	const x = new Complex128Array( [ 99.0, 99.0 ] );
	const y = new Complex128Array( [ 99.0, 99.0 ] );
	const c = new Float64Array( [ 99.0 ] );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 0, x, 1, 0, y, 1, 0, c, 1, 0 );
	assert.equal( xv[ 0 ], 99.0 );
	assert.equal( xv[ 1 ], 99.0 );
	assert.equal( yv[ 0 ], 99.0 );
	assert.equal( yv[ 1 ], 99.0 );
	assert.equal( c[ 0 ], 99.0 );
});

test( 'zlargv: all y=0 (cosines=1, sines=0)', function t() {

	const tc = all_y_zero;
	const x = new Complex128Array( [ 1.0, 2.0, 3.0, 4.0, 5.0, 0.0 ] );
	const y = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	const c = new Float64Array( 3 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 3, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: all x=0', function t() {

	const tc = all_x_zero;
	const x = new Complex128Array( [ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 ] );
	const y = new Complex128Array( [ 5.0, 0.0, 3.0, 4.0, 0.0, 7.0 ] );
	const c = new Float64Array( 3 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 3, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: non-unit strides', function t() {

	const tc = stride;
	const x = new Complex128Array( [ 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0 ] ); // eslint-disable-line max-len
	const y = new Complex128Array( [ 4.0, 0.0, 0.0, 0.0, 7.0, 0.0, 0.0, 0.0, 3.0, 1.0 ] ); // eslint-disable-line max-len
	const c = new Float64Array( 6 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 3, x, 2, 0, y, 2, 0, c, 2, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: x with only imaginary parts', function t() {

	const tc = imag_only_x;
	const x = new Complex128Array( [ 0.0, 3.0, 0.0, 5.0 ] );
	const y = new Complex128Array( [ 4.0, 0.0, 12.0, 0.0 ] );
	const c = new Float64Array( 2 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 2, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: large values (near overflow rescaling)', function t() {

	const tc = large_values;
	const x = new Complex128Array( [ 1e150, 1e150, 1e-150, 1e-150 ] );
	const y = new Complex128Array( [ 1e150, 0.0, 1e-150, 0.0 ] );
	const c = new Float64Array( 2 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 2, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: small values (near underflow rescaling)', function t() {

	const tc = small_values;
	const x = new Complex128Array( [ 1e-300, 2e-300 ] );
	const y = new Complex128Array( [ 3e-300, 1e-300 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: both zero', function t() {

	const tc = both_zero;
	const x = new Complex128Array( [ 0.0, 0.0 ] );
	const y = new Complex128Array( [ 0.0, 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: |f| small relative to |g|', function t() {

	const tc = f_small_vs_g;
	const x = new Complex128Array( [ 1e-200, 1e-200 ] );
	const y = new Complex128Array( [ 1.0, 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: |f| >> |g| (normal path)', function t() {

	const tc = f_large_vs_g;
	const x = new Complex128Array( [ 10.0, 5.0 ] );
	const y = new Complex128Array( [ 1.0, 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: negative y', function t() {

	const tc = negative_y;
	const x = new Complex128Array( [ 2.0, 3.0 ] );
	const y = new Complex128Array( [ -4.0, 2.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: f=0, g complex', function t() {

	const tc = f_zero_g_complex;
	const x = new Complex128Array( [ 0.0, 0.0 ] );
	const y = new Complex128Array( [ 3.0, 4.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: f small, ABS1(f) > 1', function t() {

	const tc = f_small_abs1_gt_one;
	const x = new Complex128Array( [ 2.0, 0.0 ] );
	const y = new Complex128Array( [ 1e200, 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: f small, ABS1(f) <= 1', function t() {

	const tc = f_small_abs1_le_one;
	const x = new Complex128Array( [ 0.5, 0.3 ] );
	const y = new Complex128Array( [ 1e200, 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: very large values (overflow scaling)', function t() {

	const tc = very_large;
	const x = new Complex128Array( [ 1e200, 1e200 ] );
	const y = new Complex128Array( [ 1e200, 1e200 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-12, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: overflow scaling, common path (count > 0)', function t() {

	const tc = overflow_common_path;
	const x = new Complex128Array( [ 1e250, 0.0 ] );
	const y = new Complex128Array( [ 1e200, 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertArrayClose( toArray( xv ), tc.x, 1e-14, 'x' );
	assertArrayClose( toArray( yv ), tc.y, 1e-14, 'y' );
	assertArrayClose( toArray( c ), tc.c, 1e-14, 'c' );
});

test( 'zlargv: offset support', function t() {

	const tc = basic;
	const x = new Complex128Array( [ 999.0, 999.0, 3.0, 1.0 ] );
	const y = new Complex128Array( [ 999.0, 999.0, 0.0, 0.0 ] );
	const c = new Float64Array( [ 999.0, 0.0 ] );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 1, y, 1, 1, c, 1, 1 );
	assert.equal( xv[ 0 ], 999.0 );
	assert.equal( xv[ 1 ], 999.0 );
	assert.equal( yv[ 0 ], 999.0 );
	assert.equal( yv[ 1 ], 999.0 );
	assert.equal( c[ 0 ], 999.0 );
	assertClose( c[ 1 ], tc.c[ 0 ], 1e-14, 'c[1]' );
	assertClose( xv[ 2 ], tc.x[ 0 ], 1e-14, 'x re' );
	assertClose( xv[ 3 ], tc.x[ 1 ], 1e-14, 'x im' );
});

test( 'zlargv: mathematical property (rotation zeros out y)', function t() {
	let resR, resI, sr, si, ci, i;

	const x = new Complex128Array( [ 3.0, 1.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0 ] );
	const y = new Complex128Array( [ 4.0, 0.0, 5.0, 0.0, 3.0, 1.0, -4.0, 2.0 ] );
	const c = new Float64Array( 4 );
	const yv = reinterpret( y, 0 );
	const xOrigR = [ 3.0, 0.0, 1.0, 2.0 ];
	const xOrigI = [ 1.0, 0.0, 2.0, 3.0 ];
	const yOrigR = [ 4.0, 5.0, 3.0, -4.0 ];
	const yOrigI = [ 0.0, 0.0, 1.0, 2.0 ];
	zlargv( 4, x, 1, 0, y, 1, 0, c, 1, 0 );
	for ( i = 0; i < 4; i += 1 ) {
		// The rotation is:
		// ( c      s  ) ( x_orig ) = ( r )
		// (-conj(s) c ) ( y_orig ) = ( 0 )
		// Check: -conj(s)*x_orig + c*y_orig should be ~0
		sr = yv[ i * 2 ];
		si = yv[ ( i * 2 ) + 1 ];
		ci = c[ i ];

		// -conj(s)*x_orig + c*y_orig
		resR = ( -sr * xOrigR[ i ] ) - ( si * xOrigI[ i ] ) + ( ci * yOrigR[ i ] ); // eslint-disable-line max-len
		resI = ( si * xOrigR[ i ] ) - ( sr * xOrigI[ i ] ) + ( ci * yOrigI[ i ] ); // eslint-disable-line max-len

		assert.ok( Math.abs( resR ) < 1e-12, 'rotation zeros out y real part [' + i + ']: residual=' + resR ); // eslint-disable-line max-len
		assert.ok( Math.abs( resI ) < 1e-12, 'rotation zeros out y imag part [' + i + ']: residual=' + resI ); // eslint-disable-line max-len
	}
});

test( 'zlargv: max(|f|,|g|) between 2^-511 and SAFMN2 = 2^-484 is rescaled as in the reference (ticket 0089)', function t() {
	// Reference: EPS = DLAMCH('E') = 2^-53, so SAFMN2 = 2^INT(LOG2(SAFMIN/EPS)/2) = 2^-484. Here SCALE = |g| = 1.1*2^-490 <= SAFMN2, so the reference scales f and g up by 2^484 and |FS|^2 stays normal. Without that scaling (SAFMN2 = 2^-511), |f|^2 is subnormal, the F2 <= SAFMIN branch is taken, and c rounds to 1.0748573748225514e-12. Expected values are the output of the reference Fortran ZLARGV for these inputs.
	const x = new Complex128Array( [ 1.3 * Math.pow( 2.0, -530 ), 0.0 ] );
	const y = new Complex128Array( [ 1.1 * Math.pow( 2.0, -490 ), 0.0 ] );
	const c = new Float64Array( 1 );
	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assert.strictEqual( c[ 0 ], 1.0748573748225516e-12 );
	assert.strictEqual( xv[ 0 ], 3.441080319845955e-148 );
	assert.strictEqual( xv[ 1 ], 0.0 );
	assert.strictEqual( yv[ 0 ], 1.0 );
	assert.strictEqual( yv[ 1 ], 0.0 );
});

test( 'zlargv: matches the reference on signed zeros in every branch, bit for bit in the reference-exact mode (ticket 0152)', function t() {
	const tc = signed_zeros;
	const x = new Complex128Array( [
		3.0, -0.0,
		-0.0, 2.0,
		-3.0, -0.0,
		1.0e250, -0.0,
		-1.0e200, -0.0,
		1.0e-200, -0.0,
		-1.0e-200, -0.0,
		1.0e-170, -0.0,
		-1.0e-170, -0.0,
		2.0, -0.0,
		-2.0, -0.0,
		-0.0, -0.0,
		-0.0, -0.0
	] );
	const y = new Complex128Array( [
		4.0, -0.0,
		-0.0, -1.0,
		-0.0, 4.0,
		-0.0, 1.0e200,
		1.0e200, -0.0,
		-0.0, 1.0e-200,
		-0.0, -0.0,
		-0.0, -1.0,
		2.0, -0.0,
		-0.0, 1.0e200,
		1.0e200, -0.0,
		3.0, -0.0,
		-0.0, -3.0
	] );
	const c = new Float64Array( 13 );
	zlargv( 13, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertReference( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
	assertReference( Array.from( reinterpret( y, 0 ) ), tc.y, 'y' );
	assertReference( Array.from( c ), tc.c, 'c' );
});

test( 'zlargv: |f|^2 equal to max(|g|^2, 1)*safmin takes the small-f branch (the test is <=)', function t() {
	// F = 2^-511, G = (0.5, 0.5): F2 = 2^-1022 = SAFMIN exactly.
	const tc = f2_equals_safmin;
	const x = new Complex128Array( [ Math.pow( 2.0, -511 ), 0.0 ] );
	const y = new Complex128Array( [ 0.5, 0.5 ] );
	const c = new Float64Array( 1 );
	zlargv( 1, x, 1, 0, y, 1, 0, c, 1, 0 );
	assertReference( Array.from( reinterpret( x, 0 ) ), tc.x, 'x' );
	assertReference( Array.from( reinterpret( y, 0 ) ), tc.y, 'y' );
	assertReference( Array.from( c ), tc.c, 'c' );
});
