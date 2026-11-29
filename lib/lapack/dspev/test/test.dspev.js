/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dspev from './../lib/dspev.js';


// TESTS //

test( 'dspev is a function', function t() {
	assert.strictEqual( typeof dspev, 'function', 'is a function' );
});

test( 'dspev has expected arity', function t() {
	assert.strictEqual( dspev.length, 10, 'has expected arity' );
});

test( 'dspev throws TypeError for invalid order', function t() {
	assert.throws( function throws() {
		dspev( 'invalid', 2, 'upper', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dspev throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dspev( 'row-major', 2, 'invalid', new Float64Array( 4 ), new Float64Array( 4 ), 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dspev throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dspev( 'row-major', 'no-vectors', 'upper', -1, new Float64Array( 4 ), 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ) );
	}, RangeError );
});
