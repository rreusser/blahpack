/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlarfg from './../lib/dlarfg.js';
import base from './../lib/base.js';


// TESTS //

test( 'dlarfg is a function', function t() {
	assert.strictEqual( typeof dlarfg, 'function', 'is a function' );
});

test( 'dlarfg has expected arity', function t() {
	assert.strictEqual( dlarfg.length, 5, 'has expected arity' );
});

test( 'dlarfg throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlarfg( -1, 2, 2, 1, 2 );
	}, RangeError );
});

test( 'dlarfg: a negative X stride with N >= 3 reads the N-1 elements x(2:N) (X has N-1 elements)', function t() {
	const N = 4;
	const xl = [ 1.0, -2.0, 0.5 ];
	const ealpha = new Float64Array( [ 3.0 ] );
	const etau = new Float64Array( 1 );
	const ex = new Float64Array( xl );
	const alpha = new Float64Array( [ 3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( xl.slice().reverse() );
	let out;
	let i;

	base( N, ealpha, 0, ex, 1, 0, etau, 0 );
	out = dlarfg( N, alpha, x, -1, tau );
	assert.strictEqual( out, x );
	assert.ok( Object.is( alpha[ 0 ], ealpha[ 0 ] ), 'alpha' );
	assert.ok( Object.is( tau[ 0 ], etau[ 0 ] ), 'tau' );
	for ( i = 0; i < N - 1; i++ ) {
		assert.ok( Object.is( x[ N - 2 - i ], ex[ i ] ), 'x[' + i + ']' );
	}
});
