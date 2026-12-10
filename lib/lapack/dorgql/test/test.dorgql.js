/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgeqlf from '../../dgeqlf/lib/base.js';
import base from './../lib/base.js';
import dorgql from './../lib/dorgql.js';


// TESTS //

test( 'dorgql is a function', function t() {
	assert.strictEqual( typeof dorgql, 'function', 'is a function' );
});

test( 'dorgql has expected arity', function t() {
	assert.strictEqual( dorgql.length, 9, 'has expected arity' );
});

test( 'dorgql throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dorgql( 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dorgql throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dorgql( 'row-major', -1, new Float64Array( 4 ), new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorgql throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dorgql( 'row-major', new Float64Array( 4 ), -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorgql throws RangeError for negative K', function t() {
	assert.throws( function throws() {
		dorgql( 'row-major', new Float64Array( 4 ), new Float64Array( 4 ), -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dorgql: WORK = null allocates the optimal workspace (blocked path, K = 140 > NX = 128)', function t() {
	const N = 140;
	const A = new Float64Array( N * N );
	const TAU = new Float64Array( N );
	let err, dot, i, j, k;
	for ( i = 0; i < A.length; i++ ) {
		A[ i ] = Math.sin( ( ( i + 1 ) * 7 ) + ( Math.floor( i / N ) * 13 ) );
	}
	dgeqlf( N, N, A, 1, N, 0, TAU, 1, 0, new Float64Array( ( N * 64 ) + 4096 ), 1, 0 );
	const info = dorgql( 'column-major', N, N, N, A, N, TAU, 1, null );
	assert.strictEqual( info, 0, 'returns 0' );
	err = 0.0;
	for ( i = 0; i < N; i++ ) {
		for ( j = 0; j < N; j++ ) {
			dot = ( i === j ) ? -1.0 : 0.0;
			for ( k = 0; k < N; k++ ) {
				dot += A[ ( i * N ) + k ] * A[ ( j * N ) + k ];
			}
			err = Math.max( err, Math.abs( dot ) );
		}
	}
	assert.ok( err <= 1e-12, 'Q^T Q = I: ' + err );
});

test( 'dorgql: a negative TAU stride with K < N reads the K reflectors (TAU has K elements)', function t() {
	const M = 5;
	const N = 4;
	const K = 2;
	const A0 = new Float64Array( M * N );
	let i;
	for ( i = 0; i < A0.length; i++ ) {
		A0[ i ] = Math.sin( ( i * 1.7 ) + 0.3 );
	}
	const TAU = new Float64Array( [ 1.25, 1.5 ] );
	const expected = new Float64Array( A0 );
	const infoExpected = base( M, N, K, expected, 1, M, 0, TAU, 1, 0, new Float64Array( N * 64 ), 1, 0 );

	// Logical TAU[ i ] at physical index K-1-i:
	const TAUrev = new Float64Array( [ TAU[ 1 ], TAU[ 0 ] ] );
	const actual = new Float64Array( A0 );
	const info = dorgql( 'column-major', M, N, K, actual, M, TAUrev, -1, new Float64Array( N * 64 ) );
	assert.strictEqual( info, infoExpected, 'info' );
	assert.deepStrictEqual( actual, expected, 'A' );
	assert.deepStrictEqual( TAUrev, new Float64Array( [ TAU[ 1 ], TAU[ 0 ] ] ), 'TAU' );
});
