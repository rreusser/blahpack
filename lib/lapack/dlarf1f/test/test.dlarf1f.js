/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlarf1f from './../lib/dlarf1f.js';
import strided from './../lib/strided.js';
import { assertNullWorkspaceSufficient, values } from '../../../../test/harness/nullwork.js';


// TESTS //

test( 'dlarf1f is a function', function t() {
	assert.strictEqual( typeof dlarf1f, 'function', 'is a function' );
});

test( 'dlarf1f has expected arity', function t() {
	assert.strictEqual( dlarf1f.length, 10, 'has expected arity' );
});

test( 'dlarf1f throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dlarf1f( 'invalid', 'left', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dlarf1f throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		dlarf1f( 'row-major', 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dlarf1f throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dlarf1f( 'row-major', 'left', -1, new Float64Array( 4 ), 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dlarf1f throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlarf1f( 'row-major', 'left', new Float64Array( 4 ), -1, 2, 1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});

// CONVENTIONS D5c (ticket 0060): with WORK = null the wrapper must allocate a
// sufficient workspace, so results are identical to an ample caller buffer.
test( 'dlarf1f: WORK = null allocates a sufficient workspace (both sides)', function t() {
	const M = 5;
	const N = 4;
	[ 'left', 'right' ].forEach( function each( side ) {
		const nq = ( side === 'left' ) ? M : N;
		assertNullWorkspaceSufficient( dlarf1f, function args() {
			return [ 'column-major', side, M, N, values( nq, 1 ), 1, 0.7, values( M * N, 2 ), M, null ];
		}, 9, function ample() {
			return new Float64Array( 1000 );
		}, 'dlarf1f ' + side );
	});
});

test( 'dlarf1f: layouts and a negative strideV agree with the strided form (v has length N for side right)', function t() {
	const M = 2;
	const N = 4;
	const Ccol = new Float64Array( [ 1.0, -2.0, 3.0, 0.5, -1.5, 2.5, 4.0, -3.0 ] );
	const Crow = new Float64Array( [ 1.0, 3.0, -1.5, 4.0, -2.0, 0.5, 2.5, -3.0 ] );
	const vfwd = new Float64Array( [ 0.3, -0.7, 0.2, 0.9 ] );
	const vrev = new Float64Array( [ 0.9, 0.2, -0.7, 0.3 ] );
	const expected = strided( 'right', M, N, vfwd, 1, 0, 1.3, Ccol.slice(), 1, M, 0, new Float64Array( M ), 1, 0 );
	const outCol = dlarf1f( 'column-major', 'right', M, N, vrev, -1, 1.3, Ccol.slice(), M, null );
	const outRow = dlarf1f( 'row-major', 'right', M, N, vrev, -1, 1.3, Crow.slice(), N, null );
	let i, j;
	for ( i = 0; i < M; i++ ) {
		for ( j = 0; j < N; j++ ) {
			assert.ok( Math.abs( outCol[ i + ( j * M ) ] - expected[ i + ( j * M ) ] ) <= 1e-15, 'column-major (' + i + ',' + j + ')' );
			assert.ok( Math.abs( outRow[ ( i * N ) + j ] - expected[ i + ( j * M ) ] ) <= 1e-15, 'row-major (' + i + ',' + j + ')' );
		}
	}
});
