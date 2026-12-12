/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dspgvx from './../lib/dspgvx.js';


// TESTS //

test( 'dspgvx is a function', function t() {
	assert.strictEqual( typeof dspgvx, 'function', 'is a function' );
});

test( 'dspgvx has expected arity', function t() {
	assert.strictEqual( dspgvx.length, 22, 'has expected arity' );
});

test( 'dspgvx throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dspgvx( 'invalid', 2, 2, 2, 'upper', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, TypeError );
});

test( 'dspgvx throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dspgvx( 'row-major', 2, 2, 2, 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, TypeError );
});

test( 'dspgvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dspgvx( 'row-major', 2, 'no-vectors', 'all', 'upper', -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, RangeError );
});

test( 'dspgvx validates 0-based index bounds (il >= 0, iu in [il, N-1])', function t() {
	let info;
	let m;

	/**
	* Calls dspgvx with range "index" on a 3-by-3 (or 0-by-0) pencil.
	*
	* @private
	* @param {NonNegativeInteger} N - order
	* @param {integer} il - lower index bound
	* @param {integer} iu - upper index bound
	* @returns {integer} status code
	*/
	function call( N, il, iu ) {
		const AP = new Float64Array( [ 2.0, 1.0, 3.0, 0.0, 1.0, 4.0 ] );
		const BP = new Float64Array( [ 2.0, 0.0, 2.0, 0.0, 0.0, 2.0 ] );
		m = new Int32Array( 1 );
		return dspgvx( 'column-major', 1, 'no-vectors', 'index', 'upper', N, AP, BP, 0.0, 0.0, il, iu, 0.0, m, new Float64Array( 3 ), 1, new Float64Array( 9 ), 3, new Float64Array( 24 ), new Int32Array( 15 ), new Int32Array( 3 ), 1 );
	}

	assert.throws( function throws() {
		call( 3, -1, 2 );
	}, /Eleventh argument is invalid/ );
	assert.throws( function throws() {
		call( 3, 0, 3 );
	}, /Twelfth argument is invalid/ );
	assert.throws( function throws() {
		call( 3, 2, 1 );
	}, /Twelfth argument is invalid/ );
	info = call( 3, 2, 2 );
	assert.strictEqual( info, 0, 'info (il = iu = N-1)' );
	assert.strictEqual( m[ 0 ], 1, 'M (il = iu = N-1)' );
	info = call( 3, 0, 2 );
	assert.strictEqual( info, 0, 'info (il = 0, iu = N-1)' );
	assert.strictEqual( m[ 0 ], 3, 'M (il = 0, iu = N-1)' );
	info = call( 0, 0, -1 );
	assert.strictEqual( info, 0, 'info (N = 0)' );
	assert.strictEqual( m[ 0 ], 0, 'M (N = 0)' );
});
