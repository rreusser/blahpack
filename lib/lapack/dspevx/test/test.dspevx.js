/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dspevx from './../lib/dspevx.js';


// TESTS //

test( 'dspevx is a function', function t() {
	assert.strictEqual( typeof dspevx, 'function', 'is a function' );
});

test( 'dspevx has expected arity', function t() {
	assert.strictEqual( dspevx.length, 20, 'has expected arity' );
});

test( 'dspevx throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dspevx( 'invalid', 2, 2, 'upper', new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, TypeError );
});

test( 'dspevx throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dspevx( 'row-major', 2, 2, 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, TypeError );
});

test( 'dspevx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dspevx( 'row-major', 'no-vectors', 'all', 'upper', -1, new Float64Array( 4 ), 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, RangeError );
});

test( 'dspevx validates 0-based index bounds (il in [0, N-1], iu in [il, N-1])', function t() {
	const AP = new Float64Array( [ 2.0, 1.0, 3.0, 0.0, 1.0, 4.0 ] );
	let info;
	let m;

	/**
	* Calls dspevx with range "index" on a 3-by-3 (or 0-by-0) matrix.
	*
	* @private
	* @param {NonNegativeInteger} N - order
	* @param {integer} il - lower index bound
	* @param {integer} iu - upper index bound
	* @returns {integer} status code
	*/
	function call( N, il, iu ) {
		m = new Int32Array( 1 );
		return dspevx( 'column-major', 'no-vectors', 'index', 'upper', N, new Float64Array( AP ), 0.0, 0.0, il, iu, 0.0, m, new Float64Array( 3 ), 1, new Float64Array( 9 ), 3, new Float64Array( 24 ), new Int32Array( 15 ), new Int32Array( 3 ), 1 );
	}

	assert.throws( function throws() {
		call( 3, -1, 2 );
	}, /Ninth argument is invalid/ );
	assert.throws( function throws() {
		call( 3, 3, 2 );
	}, /Ninth argument is invalid/ );
	assert.throws( function throws() {
		call( 3, 0, 3 );
	}, /Tenth argument is invalid/ );
	assert.throws( function throws() {
		call( 3, 2, 1 );
	}, /Tenth argument is invalid/ );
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
