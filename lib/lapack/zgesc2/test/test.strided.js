/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgesc2 from './../lib/strided.js';

// FIXTURES //

import basic_2x2 from './fixtures/basic_2x2.json' with { type: 'json' };
import basic_3x3 from './fixtures/basic_3x3.json' with { type: 'json' };
import basic_4x4 from './fixtures/basic_4x4.json' with { type: 'json' };
import n_equals_1 from './fixtures/n_equals_1.json' with { type: 'json' };
import complex_modulus_scale from './fixtures/complex_modulus_scale.json' with { type: 'json' };
import scale_threshold from './fixtures/scale_threshold.json' with { type: 'json' };
import signed_zero_real_pivot from './fixtures/signed_zero_real_pivot.json' with { type: 'json' };
import signed_zero_imag_pivot from './fixtures/signed_zero_imag_pivot.json' with { type: 'json' };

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
* Converts a typed array to a plain array.
*
* @private
* @param {TypedArray} arr - input array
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

test( 'zgesc2: main export is a function', function t() {
	assert.strictEqual( typeof zgesc2, 'function' );
});

test( 'zgesc2: basic_2x2', function t() {

	const tc = basic_2x2;
	const N = 2;
	const A = new Complex128Array( tc.A );
	const IPIV = new Int32Array( tc.ipiv.map( function sub1( v ) {
		return v - 1;
	} ) );
	const JPIV = new Int32Array( tc.jpiv.map( function sub1( v ) {
		return v - 1;
	} ) );
	const RHS = new Complex128Array( [ 10.0, 3.0, 7.0, 4.0 ] );
	const scale = new Float64Array( 1 );
	zgesc2( N, A, 1, N, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
	const Rv = reinterpret( RHS, 0 );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( toArray( Rv ), tc.rhs, 1e-12, 'rhs' );
});

test( 'zgesc2: basic_3x3', function t() {

	const tc = basic_3x3;
	const N = 3;
	const A = new Complex128Array( tc.A );
	const IPIV = new Int32Array( tc.ipiv.map( function sub1( v ) {
		return v - 1;
	} ) );
	const JPIV = new Int32Array( tc.jpiv.map( function sub1( v ) {
		return v - 1;
	} ) );
	const RHS = new Complex128Array( [ 4.0, 0.5, 10.0, 1.0, 24.0, 0.5 ] );
	const scale = new Float64Array( 1 );
	zgesc2( N, A, 1, N, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
	const Rv = reinterpret( RHS, 0 );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( toArray( Rv ), tc.rhs, 1e-12, 'rhs' );
});

test( 'zgesc2: basic_4x4', function t() {

	const tc = basic_4x4;
	const N = 4;
	const A = new Complex128Array( tc.A );
	const IPIV = new Int32Array( tc.ipiv.map( function sub1( v ) {
		return v - 1;
	} ) );
	const JPIV = new Int32Array( tc.jpiv.map( function sub1( v ) {
		return v - 1;
	} ) );
	const RHS = new Complex128Array( [ 13.5, 0.5, 11.5, 2.5, 17.0, -0.5, 13.0, 2.5 ] ); // eslint-disable-line max-len
	const scale = new Float64Array( 1 );
	zgesc2( N, A, 1, N, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
	const Rv = reinterpret( RHS, 0 );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( toArray( Rv ), tc.rhs, 1e-12, 'rhs' );
});

test( 'zgesc2: n_equals_1', function t() {

	const tc = n_equals_1;
	const N = 1;
	const A = new Complex128Array( [ 5.0, 2.0 ] );
	const IPIV = new Int32Array( [ 0 ] );
	const JPIV = new Int32Array( [ 0 ] );
	const RHS = new Complex128Array( [ 15.0, 6.0 ] );
	const scale = new Float64Array( 1 );
	zgesc2( N, A, 1, 1, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
	const Rv = reinterpret( RHS, 0 );
	assertClose( scale[ 0 ], tc.scale, 1e-14, 'scale' );
	assertArrayClose( toArray( Rv ), tc.rhs, 1e-12, 'rhs' );
});


// COMPLEX MODULUS (ticket 0146) //

test( 'zgesc2: TEMP = 0.5 / ABS( RHS(I) ) matches the reference bit for bit (complex ABS is hypot)', function t() {
	const tc = complex_modulus_scale;
	const A = new Complex128Array( [ 1.0e-300, 1.0e-300 ] );
	const IPIV = new Int32Array( [ 0 ] );
	const JPIV = new Int32Array( [ 0 ] );
	const RHS = new Complex128Array( [ 0.6, 0.7 ] );
	const scale = new Float64Array( 1 );
	zgesc2( 1, A, 1, 1, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
	assert.ok( Object.is( scale[ 0 ], tc.scale ), 'scale: expected ' + tc.scale + ', got ' + scale[ 0 ] );
	assert.deepStrictEqual( toArray( reinterpret( RHS, 0 ) ), tc.rhs, 'rhs' );
});

test( 'zgesc2: 2*SMLNUM*ABS( RHS(I) ) equal to ABS( A(N,N) ) is not .GT., so RHS is not scaled, as in the reference', function t() {
	const tc = scale_threshold;
	const A = new Complex128Array( tc.a_in );
	const RHS = new Complex128Array( [ 0.0, 1.0 ] );
	const scale = new Float64Array( 1 );
	zgesc2( 1, A, 1, 1, 0, RHS, 1, 0, new Int32Array( [ 0 ] ), 1, 0, new Int32Array( [ 0 ] ), 1, 0, scale );
	assert.ok( Object.is( scale[ 0 ], tc.scale ), 'scale: expected ' + tc.scale + ', got ' + scale[ 0 ] );
	assert.deepStrictEqual( toArray( reinterpret( RHS, 0 ) ), tc.rhs, 'rhs' );
});

test( 'zgesc2: TEMP = ONE / A(i,i) keeps the reference\'s signed zeros (real and imaginary pivots)', function t() {
	const cases = [ [ 2.0, 0.0, signed_zero_real_pivot ], [ -0.0, 2.0, signed_zero_imag_pivot ] ]; // eslint-disable-line max-len
	let scale;
	let IPIV;
	let JPIV;
	let RHS;
	let tc;
	let A;
	let c;
	for ( c = 0; c < cases.length; c++ ) {
		tc = cases[ c ][ 2 ];
		A = new Complex128Array( [ cases[ c ][ 0 ], cases[ c ][ 1 ] ] );
		IPIV = new Int32Array( [ 0 ] );
		JPIV = new Int32Array( [ 0 ] );
		RHS = new Complex128Array( [ 1.0, -0.0 ] );
		scale = new Float64Array( 1 );
		zgesc2( 1, A, 1, 1, 0, RHS, 1, 0, IPIV, 1, 0, JPIV, 1, 0, scale );
		assert.ok( Object.is( scale[ 0 ], tc.scale ), tc.name + ' scale' );
		assert.deepStrictEqual( Array.from( reinterpret( RHS, 0 ) ), tc.rhs, tc.name + ' rhs' );
	}
});
