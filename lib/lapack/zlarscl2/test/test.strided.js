
// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zlarscl2 from './../lib/strided.js';
import { EXACT_ONLY, assertReference } from '../../../../test/harness/exact.js';

// FIXTURES //

import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import single_element from './fixtures/single_element.json' with { type: 'json' };
import rect_2x3 from './fixtures/rect_2x3.json' with { type: 'json' };
import rect_3x2 from './fixtures/rect_3x2.json' with { type: 'json' };
import ldx_gt_m from './fixtures/ldx_gt_m.json' with { type: 'json' };
import signed_zeros from './fixtures/signed_zeros.json' with { type: 'json' };
import negative_zero_d from './fixtures/negative_zero_d.json' with { type: 'json' };

// FUNCTIONS //

function assertArrayClose( actual, expected, tol, msg ) {
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	for ( i = 0; i < expected.length; i += 1 ) {
		assert.ok(
			Math.abs( actual[ i ] - expected[ i ] ) <= tol * ( ( expected[ i ] === 0.0 ) ? 1.0 : Math.abs( expected[ i ] ) ),
			msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ]
		);
	}
}

// TESTS //

test( 'zlarscl2 is a function', function t() {
	assert.strictEqual( typeof zlarscl2, 'function' );
});

test( 'zlarscl2: basic_3x3', function t() {
	const tc = basic_3x3;
	const x = new Complex128Array( [
		1, 2, 3, 4, 5, 6,
		7, 8, 9, 10, 11, 12,
		13, 14, 15, 16, 17, 18
	] );
	const d = new Float64Array( [ 2, 3, 4 ] );
	zlarscl2( 3, 3, d, 1, 0, x, 1, 3, 0 );
	const view = reinterpret( x, 0 );
	assertArrayClose( Array.from( view ), tc.x, 1e-14, 'x' );
});

test( 'zlarscl2: m_zero (quick return)', function t() {
	const x = new Complex128Array( [ 99, 88 ] );
	const d = new Float64Array( [ 2, 3, 4 ] );
	zlarscl2( 0, 3, d, 1, 0, x, 1, 3, 0 );
	const view = reinterpret( x, 0 );
	assert.strictEqual( view[ 0 ], 99.0 );
	assert.strictEqual( view[ 1 ], 88.0 );
});

test( 'zlarscl2: n_zero (quick return)', function t() {
	const x = new Complex128Array( [ 99, 88 ] );
	const d = new Float64Array( [ 2, 3, 4 ] );
	zlarscl2( 3, 0, d, 1, 0, x, 1, 3, 0 );
	const view = reinterpret( x, 0 );
	assert.strictEqual( view[ 0 ], 99.0 );
	assert.strictEqual( view[ 1 ], 88.0 );
});

test( 'zlarscl2: single_element', function t() {
	const tc = single_element;
	const x = new Complex128Array( [ 5, -3 ] );
	const d = new Float64Array( [ 3 ] );
	zlarscl2( 1, 1, d, 1, 0, x, 1, 1, 0 );
	const view = reinterpret( x, 0 );
	assertArrayClose( Array.from( view ), tc.x, 1e-14, 'x' );
});

test( 'zlarscl2: rect_2x3', function t() {
	const tc = rect_2x3;
	const x = new Complex128Array( [
		1, 0.5, 2, 1,
		3, 1.5, 4, 2,
		5, 2.5, 6, 3
	] );
	const d = new Float64Array( [ 0.5, 2.0 ] );
	zlarscl2( 2, 3, d, 1, 0, x, 1, 2, 0 );
	const view = reinterpret( x, 0 );
	assertArrayClose( Array.from( view ), tc.x, 1e-14, 'x' );
});

test( 'zlarscl2: rect_3x2', function t() {
	const tc = rect_3x2;
	const x = new Complex128Array( [
		1, -1, 2, -2, 3, -3,
		4, -4, 5, -5, 6, -6
	] );
	const d = new Float64Array( [ 10, 20, 30 ] );
	zlarscl2( 3, 2, d, 1, 0, x, 1, 3, 0 );
	const view = reinterpret( x, 0 );
	assertArrayClose( Array.from( view ), tc.x, 1e-14, 'x' );
});

// The default (componentwise) mode divides by D(i) = 0 as ( xr/0, xi/0 ), which gives Inf where gfortran's division by ( 0, +0 ) gives NaN (C6):
test( 'zlarscl2: negative and zero values in D', { 'skip': EXACT_ONLY }, function t() {
	const x = new Complex128Array( [
		1, 2, 3, 4,
		5, 6, 7, 8
	] );
	const d = new Float64Array( [ -1, 0 ] );
	zlarscl2( 2, 2, d, 1, 0, x, 1, 2, 0 );
	assertReference( reinterpret( x, 0 ), negative_zero_d.x, 'x' );
});

test( 'zlarscl2: divides by a negative D(i) and gives a componentwise quotient by a zero D(i) in the default mode', function t() {
	const x = new Complex128Array( [
		1, 2, 3, 4,
		5, 6, 7, 8
	] );
	const d = new Float64Array( [ -1, 0 ] );
	zlarscl2( 2, 2, d, 1, 0, x, 1, 2, 0 );
	const view = reinterpret( x, 0 );
	assert.strictEqual( view[ 0 ], -1.0 );
	assert.strictEqual( view[ 1 ], -2.0 );
	assert.strictEqual( view[ 4 ], -5.0 );
	assert.strictEqual( view[ 5 ], -6.0 );
	if ( EXACT_ONLY ) {
		assert.strictEqual( view[ 2 ], Infinity );
		assert.strictEqual( view[ 7 ], Infinity );
	} else {
		assert.ok( Number.isNaN( view[ 2 ] ) );
		assert.ok( Number.isNaN( view[ 7 ] ) );
	}
});

test( 'zlarscl2: a complex divided by a real carries the reference zero signs (ticket 0143)', function t() {
	const x = new Complex128Array( [ -0.0, 1.0, -2.0, -0.0, -0.0, -0.0, 3.0, 0.0 ] );
	const d = new Float64Array( [ 2.0, 3.0, -4.0, -5.0 ] );
	zlarscl2( 4, 1, d, 1, 0, x, 1, 4, 0 );
	assertReference( reinterpret( x, 0 ), signed_zeros.x, 'x' );
});

test( 'zlarscl2: LDX > M (leading dimension larger than rows)', function t() {
	const tc = ldx_gt_m;

	// X is 4-by-3 in memory but we only scale rows 0..1
	const x = new Complex128Array( [
		1, 0.1, 2, 0.2, 99, 99, 99, 99,
		3, 0.3, 4, 0.4, 99, 99, 99, 99,
		5, 0.5, 6, 0.6, 99, 99, 99, 99
	] );
	const d = new Float64Array( [ 2, 3 ] );
	zlarscl2( 2, 3, d, 1, 0, x, 1, 4, 0 );
	const view = reinterpret( x, 0 );
	assertArrayClose( Array.from( view ), tc.x, 1e-14, 'x' );
});

test( 'zlarscl2: returns the output array X', function t() {
	const x = new Complex128Array( [ 1, 2, 3, 4 ] );
	const d = new Float64Array( [ 2, 3 ] );
	const out = zlarscl2( 2, 1, d, 1, 0, x, 1, 2, 0 );
	assert.strictEqual( out, x );
});

test( 'zlarscl2: supports non-unit stride for D', function t() {

	// d = [2, ?, 3] with strideD=2 uses d[0]=2, d[2]=3
	const x = new Complex128Array( [
		1, 10, 2, 20,
		3, 30, 4, 40
	] );
	const d = new Float64Array( [ 2, 999, 3 ] );
	zlarscl2( 2, 2, d, 2, 0, x, 1, 2, 0 );
	const view = reinterpret( x, 0 );

	// row 0 divided by 2: (1,10)/2=(0.5,5), (3,30)/2=(1.5,15)
	// row 1 divided by 3: (2,20)/3=(2/3,20/3), (4,40)/3=(4/3,40/3)
	assert.strictEqual( view[ 0 ], 0.5 );
	assert.strictEqual( view[ 1 ], 5.0 );
	assert.ok( Math.abs( view[ 2 ] - (2 / 3) ) < 1e-14 );
	assert.ok( Math.abs( view[ 3 ] - (20 / 3) ) < 1e-14 );
	assert.strictEqual( view[ 4 ], 1.5 );
	assert.strictEqual( view[ 5 ], 15.0 );
	assert.ok( Math.abs( view[ 6 ] - (4 / 3) ) < 1e-14 );
	assert.ok( Math.abs( view[ 7 ] - (40 / 3) ) < 1e-14 );
});

test( 'zlarscl2: supports offset for D', function t() {

	// d starts at offset 1: d[1]=2, d[2]=3
	const x = new Complex128Array( [
		1, 10, 2, 20,
		3, 30, 4, 40
	] );
	const d = new Float64Array( [ 999, 2, 3 ] );
	zlarscl2( 2, 2, d, 1, 1, x, 1, 2, 0 );
	const view = reinterpret( x, 0 );

	// row 0 divided by 2: (1,10)/2=(0.5,5), (3,30)/2=(1.5,15)
	// row 1 divided by 3: (2,20)/3=(2/3,20/3), (4,40)/3=(4/3,40/3)
	assert.strictEqual( view[ 0 ], 0.5 );
	assert.strictEqual( view[ 1 ], 5.0 );
	assert.ok( Math.abs( view[ 2 ] - (2 / 3) ) < 1e-14 );
	assert.ok( Math.abs( view[ 3 ] - (20 / 3) ) < 1e-14 );
	assert.strictEqual( view[ 4 ], 1.5 );
	assert.strictEqual( view[ 5 ], 15.0 );
	assert.ok( Math.abs( view[ 6 ] - (4 / 3) ) < 1e-14 );
	assert.ok( Math.abs( view[ 7 ] - (40 / 3) ) < 1e-14 );
});

test( 'zlarscl2: supports offset for X', function t() {

	// X starts at offset 2 (complex elements)
	const x = new Complex128Array( [
		999, 999, 999, 999,
		1, 10, 2, 20,
		3, 30, 4, 40
	] );
	const d = new Float64Array( [ 2, 3 ] );
	zlarscl2( 2, 2, d, 1, 0, x, 1, 2, 2 );
	const view = reinterpret( x, 0 );

	assert.strictEqual( view[ 0 ], 999 );
	assert.strictEqual( view[ 1 ], 999 );
	assert.strictEqual( view[ 2 ], 999 );
	assert.strictEqual( view[ 3 ], 999 );
	assert.strictEqual( view[ 4 ], 0.5 );
	assert.strictEqual( view[ 5 ], 5.0 );
	assert.ok( Math.abs( view[ 6 ] - (2 / 3) ) < 1e-14 );
	assert.ok( Math.abs( view[ 7 ] - (20 / 3) ) < 1e-14 );
	assert.strictEqual( view[ 8 ], 1.5 );
	assert.strictEqual( view[ 9 ], 15.0 );
	assert.ok( Math.abs( view[ 10 ] - (4 / 3) ) < 1e-14 );
	assert.ok( Math.abs( view[ 11 ] - (40 / 3) ) < 1e-14 );
});
