/* eslint-disable no-restricted-syntax */

/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlarfgp from './../lib/dlarfgp.js';
import base from './../lib/base.js';


// TESTS //

test( 'dlarfgp is a function', function t() {
	assert.strictEqual( typeof dlarfgp, 'function', 'is a function' );
});

test( 'dlarfgp has expected arity', function t() {
	assert.strictEqual( dlarfgp.length, 5, 'has expected arity' );
});

test( 'dlarfgp throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlarfgp( -1, new Float64Array( 1 ), new Float64Array( 1 ), 1, new Float64Array( 1 ) ); // eslint-disable-line max-len
	}, RangeError );
});

test( 'dlarfgp: basic call via wrapper produces non-negative beta', function t() {
	const alpha = new Float64Array( [ 3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( [ 4.0, 0.0, 0.0 ] );

	dlarfgp( 4, alpha, x, 1, tau );

	assert.ok( alpha[ 0 ] >= 0.0, 'beta non-negative' );
	assert.ok( tau[ 0 ] >= 0.0 && tau[ 0 ] <= 2.0, 'tau in [0, 2]' );
});

test( 'dlarfgp: N=0 quick return via wrapper', function t() {
	const alpha = new Float64Array( [ 5.0 ] );
	const tau = new Float64Array( [ 99.0 ] );
	const x = new Float64Array( 1 );
	dlarfgp( 0, alpha, x, 1, tau );
	assert.strictEqual( alpha[ 0 ], 5.0 );
	assert.strictEqual( tau[ 0 ], 0.0 );
});

test( 'dlarfgp: a negative X stride with N >= 3 reads the N-1 elements x(2:N) (X has N-1 elements)', function t() {
	const N = 4;
	const xl = [ 1.0, -2.0, 0.5 ];
	const ealpha = new Float64Array( [ -3.0 ] );
	const etau = new Float64Array( 1 );
	const ex = new Float64Array( xl );
	const alpha = new Float64Array( [ -3.0 ] );
	const tau = new Float64Array( 1 );
	const x = new Float64Array( xl.slice().reverse() );
	let out;
	let i;

	base( N, ealpha, 0, ex, 1, 0, etau, 0 );
	out = dlarfgp( N, alpha, x, -1, tau );
	assert.strictEqual( out, x );
	assert.ok( Object.is( alpha[ 0 ], ealpha[ 0 ] ), 'alpha' );
	assert.ok( Object.is( tau[ 0 ], etau[ 0 ] ), 'tau' );
	for ( i = 0; i < N - 1; i++ ) {
		assert.ok( Object.is( x[ N - 2 - i ], ex[ i ] ), 'x[' + i + ']' );
	}
});
