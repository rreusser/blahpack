/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dlasr from './../lib/dlasr.js';
import base from './../lib/base.js';


// TESTS //

test( 'dlasr is a function', function t() {
	assert.strictEqual( typeof dlasr, 'function', 'is a function' );
});

test( 'dlasr has expected arity', function t() {
	assert.strictEqual( dlasr.length, 12, 'has expected arity' );
});

test( 'dlasr throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dlasr( 'invalid', 'left', 2, 2, new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, 1, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dlasr throws TypeError for invalid side', function t() {
	assert.throws( function throws() {
		dlasr( 'row-major', 'invalid', 2, 2, new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, 2, 1, new Float64Array( 4 ), 2 );
	}, TypeError );
});

test( 'dlasr throws RangeError for negative M', function t() {
	assert.throws( function throws() {
		dlasr( 'row-major', 'left', 'variable', 'backward', -1, new Float64Array( 4 ), 2, 1, 2, 1, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'dlasr throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dlasr( 'row-major', 'left', 'variable', 'backward', new Float64Array( 4 ), -1, 2, 1, 2, 1, new Float64Array( 4 ), 2 );
	}, RangeError );
});

test( 'dlasr: negative C and S strides with side = right and M != N read the N-1 rotations (C and S have N-1 elements)', function t() {
	const M = 2;
	const N = 4;
	const cl = [ 0.6, 0.8, 0.28 ];
	const sl = [ 0.8, -0.6, 0.96 ];
	const A0 = [ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0 ];
	const expected = new Float64Array( A0 );
	const actual = new Float64Array( A0 );
	const c = new Float64Array( cl.slice().reverse() );
	const s = new Float64Array( sl.slice().reverse() );
	let out;

	// Column-major M-by-N, LDA = M:
	base( 'right', 'variable', 'forward', M, N, new Float64Array( cl ), 1, 0, new Float64Array( sl ), 1, 0, expected, 1, M, 0 );
	out = dlasr( 'column-major', 'right', 'variable', 'forward', M, N, c, -1, s, -1, actual, M );
	assert.strictEqual( out, actual );
	assert.deepStrictEqual( actual, expected );
});
