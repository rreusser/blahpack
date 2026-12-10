/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import zlarfg from './../lib/zlarfg.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import base from './../lib/base.js';


// TESTS //

test( 'zlarfg is a function', function t() {
	assert.strictEqual( typeof zlarfg, 'function', 'is a function' );
});

test( 'zlarfg has expected arity', function t() {
	assert.strictEqual( zlarfg.length, 5, 'has expected arity' );
});

test( 'zlarfg throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		zlarfg( -1, 2, 2, 1, 2 );
	}, RangeError );
});

test( 'zlarfg: a negative X stride with N >= 3 reads the N-1 elements x(2:N) (X has N-1 elements)', function t() {
	const N = 4;
	const xl = [ 1.0, 0.5, -2.0, 0.25, 0.5, -1.5 ];
	const xr = [ 0.5, -1.5, -2.0, 0.25, 1.0, 0.5 ];
	const ealpha = new Complex128Array( [ 3.0, -1.0 ] );
	const etau = new Complex128Array( 1 );
	const ex = new Complex128Array( xl );
	const alpha = new Complex128Array( [ 3.0, -1.0 ] );
	const tau = new Complex128Array( 1 );
	const x = new Complex128Array( xr );
	let out;
	let xv;
	let ev;
	let i;

	base( N, ealpha, 0, ex, 1, 0, etau, 0 );
	out = zlarfg( N, alpha, x, -1, tau );
	assert.strictEqual( out, x );
	assert.deepStrictEqual( reinterpret( alpha, 0 ), reinterpret( ealpha, 0 ) );
	assert.deepStrictEqual( reinterpret( tau, 0 ), reinterpret( etau, 0 ) );
	xv = reinterpret( x, 0 );
	ev = reinterpret( ex, 0 );
	for ( i = 0; i < N - 1; i++ ) {
		assert.ok( Object.is( xv[ 2 * ( N - 2 - i ) ], ev[ 2 * i ] ), 're x[' + i + ']' );
		assert.ok( Object.is( xv[ ( 2 * ( N - 2 - i ) ) + 1 ], ev[ ( 2 * i ) + 1 ] ), 'im x[' + i + ']' );
	}
});
