/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dstevx from './../lib/dstevx.js';


// TESTS //

test( 'dstevx is a function', function t() {
	assert.strictEqual( typeof dstevx, 'function', 'is a function' );
});

test( 'dstevx has expected arity', function t() {
	assert.strictEqual( dstevx.length, 22, 'has expected arity' );
});

test( 'dstevx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dstevx( 'column-major', 'no-vectors', 'all', -1, 2, 1, 2, 1, 2, 2, 2, 2, 2, new Float64Array( 4 ), 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 1 );
	}, RangeError );
});

test( 'dstevx: row-major Z must have room for N eigenvector columns (range = all)', function t() {
	// Regression (tickets/0001): the row-major bound was `max( 1, M )` with M
	// the Int32Array output, i.e. NaN, so an undersized LDZ was never rejected.
	function run( LDZ ) {
		const d = new Float64Array( [ 2.0, 2.0, 2.0 ] );
		const e = new Float64Array( [ 1.0, 1.0 ] );
		return dstevx( 'row-major', 'compute-vectors', 'all', 3, d, 1, e, 1, 0.0, 0.0, 0, 2, 0.0, new Int32Array( 1 ), new Float64Array( 3 ), 1, new Float64Array( 9 ), LDZ, new Float64Array( 15 ), new Int32Array( 15 ), new Int32Array( 3 ), 1 );
	}
	assert.throws( function bad() {
		run( 1 );
	}, RangeError );
	assert.strictEqual( run( 3 ), 0, 'LDZ = N is accepted' );
});

test( 'dstevx allocates WORK and IWORK when they are null', function t() {
	// T = tridiag(1, 2, 1) of order 3: eigenvalues 2 - sqrt(2), 2, 2 + sqrt(2).
	const dv = [ 2.0, 2.0, 2.0 ];
	const ev = [ 1.0, 1.0 ];
	const expected = [ 2.0 - Math.SQRT2, 2.0, 2.0 + Math.SQRT2 ];
	const M = new Int32Array( 1 );
	const w = new Float64Array( 3 );
	const Z = new Float64Array( 9 );
	const IFAIL = new Int32Array( 3 );
	let ranges;
	let info;
	let s;
	let i;
	let j;
	let k;
	ranges = [ 'all', 'index' ];
	for ( k = 0; k < ranges.length; k++ ) {
		// 'index' with abstol > 0 takes the dstebz/dstein path.
		info = dstevx( 'column-major', 'compute-vectors', ranges[ k ], 3, new Float64Array( dv ), 1, new Float64Array( ev ), 1, 0.0, 0.0, 0, 2, ( k === 0 ) ? 0.0 : 1e-14, M, w, 1, Z, 3, null, null, IFAIL, 1 );
		assert.strictEqual( info, 0 );
		assert.strictEqual( M[ 0 ], 3 );
		for ( j = 0; j < 3; j++ ) {
			assert.ok( Math.abs( w[ j ] - expected[ j ] ) <= 1e-14, 'w[' + j + ']' );
			for ( i = 0; i < 3; i++ ) {
				s = ( dv[ i ] - w[ j ] ) * Z[ ( j * 3 ) + i ];
				if ( i > 0 ) {
					s += ev[ i - 1 ] * Z[ ( j * 3 ) + i - 1 ];
				}
				if ( i < 2 ) {
					s += ev[ i ] * Z[ ( j * 3 ) + i + 1 ];
				}
				assert.ok( Math.abs( s ) <= 1e-14, 'residual (' + i + ',' + j + ')' );
			}
		}
	}
});

test( 'dstevx: il and iu are 0-based: 0 <= il <= iu <= N-1 (N > 0); il = 0, iu = -1 for N = 0', function t() {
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
		const info = dstevx( 'column-major', 'no-vectors', 'index', n, d, 1, e, 1, 0.0, 0.0, il, iu, 0.0, m, w, 1, new Float64Array( 1 ), 1, null, null, new Int32Array( Math.max( 1, n ) ), 1 );
		assert.strictEqual( info, 0, 'info' );
		return Array.from( w.subarray( 0, m[ 0 ] ) );
	}
});
