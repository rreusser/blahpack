/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dstevr from './../lib/dstevr.js';


// TESTS //

test( 'dstevr is a function', function t() {
	assert.strictEqual( typeof dstevr, 'function', 'is a function' );
});

test( 'dstevr has expected arity', function t() {
	assert.strictEqual( dstevr.length, 22, 'has expected arity' );
});

test( 'dstevr throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const m = new Int32Array( 1 );
		dstevr( 'column-major', 'no-vectors', 'all', -1, 2, 1, 2, 1, 2, 2, 2, 2, 2, m, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dstevr: null WORK and IWORK are allocated internally', function t() {
	const d = new Float64Array( [ 4.0, 6.0, 8.0, 10.0, 12.0 ] );
	const e = new Float64Array( [ 1.0, 0.5, 1.0, 0.5 ] );
	const m = new Int32Array( 1 );
	const w = new Float64Array( 5 );
	const Z = new Float64Array( 25 );
	const ISUPPZ = new Int32Array( 10 );
	const info = dstevr( 'column-major', 'compute-vectors', 'index', 5, d, 1, e, 1, 0.0, 0.0, 1, 3, 0.0, m, w, 1, Z, 5, ISUPPZ, 1, null, null );
	let i;
	assert.equal( info, 0, 'info' );
	assert.equal( m[ 0 ], 3, 'M' );
	for ( i = 1; i < 3; i++ ) {
		assert.ok( w[ i ] > w[ i - 1 ], 'ascending' );
	}
});

test( 'dstevr: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
	const N = 4;
	assert.throws( function bad() {
		runIndex( N, -1, 2 );
	}, /Eleventh argument/, 'il = -1' );
	assert.throws( function bad() {
		runIndex( N, N, N );
	}, /Eleventh argument/, 'il = N' );
	assert.throws( function bad() {
		runIndex( N, 0, N );
	}, /Twelfth argument/, 'iu = N' );
	assert.throws( function bad() {
		runIndex( N, 2, 1 );
	}, /Twelfth argument/, 'iu < il' );
	const all = runIndex( N, 0, N - 1 );
	const mid = runIndex( N, 1, 2 );
	assert.strictEqual( all.length, N, 'il = 0, iu = N-1: M' );
	assert.strictEqual( mid.length, 2, 'il = 1, iu = 2: M' );
	assert.ok( Math.abs( mid[ 0 ] - all[ 1 ] ) <= 1e-14 * all[ 1 ], 'il = 1, iu = 2: second eigenvalue' );
	assert.ok( Math.abs( mid[ 1 ] - all[ 2 ] ) <= 1e-14 * all[ 2 ], 'il = 1, iu = 2: third eigenvalue' );
	assert.deepStrictEqual( runIndex( 0, 0, -1 ), [], 'N = 0: il = 0, iu = -1' );
	assert.throws( function bad() {
		runIndex( 0, 0, 0 );
	}, /Twelfth argument/, 'N = 0: iu = 0' );

	function runIndex( n, il, iu ) {
		// T = tridiag( 1, 3, 1 ): eigenvalues 3 + 2 cos( k pi / ( n + 1 ) ) > 0.
		const d = new Float64Array( Math.max( 1, n ) ).fill( 3.0 );
		const e = new Float64Array( Math.max( 1, n ) ).fill( 1.0 );
		const m = new Int32Array( 1 );
		const w = new Float64Array( Math.max( 1, n ) );
		const info = dstevr( 'column-major', 'no-vectors', 'index', n, d, 1, e, 1, 0.0, 0.0, il, iu, 0.0, m, w, 1, new Float64Array( 1 ), 1, new Int32Array( 2 * Math.max( 1, n ) ), 1, null, null );
		assert.strictEqual( info, 0, 'info' );
		return Array.from( w.subarray( 0, m[ 0 ] ) );
	}
});
