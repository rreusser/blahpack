/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zgbsvx from './../lib/zgbsvx.js';
import bad_scale_col_zero from './fixtures/bad_scale_col_zero.json' with { type: 'json' };


// TESTS //

test( 'zgbsvx is a function', function t() {
	assert.strictEqual( typeof zgbsvx, 'function', 'is a function' );
});

test( 'zgbsvx has expected arity', function t() {
	assert.strictEqual( zgbsvx.length, 29, 'has expected arity' );
});

test( 'zgbsvx throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		const rcond = new Float64Array( 1 );
		zgbsvx( 'column-major', 2, 'invalid', new Float64Array( 4 ), 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, 2, 2, 1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, rcond, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, TypeError );
});

test( 'zgbsvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const rcond = new Float64Array( 1 );
		zgbsvx( 'column-major', 'equilibrate', 'no-transpose', -1, 2, 2, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, 2, 2, 1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, rcond, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zgbsvx throws RangeError for negative nrhs', function t() {
	assert.throws( function throws() {
		const rcond = new Float64Array( 1 );
		zgbsvx( 'column-major', 'equilibrate', 'no-transpose', new Float64Array( 4 ), 2, 2, -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, 2, 2, 1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, rcond, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'zgbsvx: fact=factored with a scale factor that is not positive returns the negative INFO (does not throw)', function t() { // eslint-disable-line max-len
	const tc = bad_scale_col_zero;
	const AB = new Complex128Array( [ 0, 0, 4, 1, -1, 0.5, 0.5, -1, 4, 1, -1, 0.5, 0.5, -1, 4, 1, -1, 0.5, 0.5, -1, 4, 1, 0, 0 ] ); // eslint-disable-line max-len
	const AFB = new Complex128Array( 4 * 4 );
	const IPIV = new Int32Array( 4 );
	const X = new Complex128Array( [ -7, -7, -7, -7, -7, -7, -7, -7 ] );
	const FERR = new Float64Array( [ -7 ] );
	const BERR = new Float64Array( [ -7 ] );
	const rcond = new Float64Array( [ -7 ] );
	const equed = [ 'column' ];
	let info = zgbsvx( 'column-major', 'not-factored', 'no-transpose', 4, 1, 1, 1, AB, 3, AFB, 4, IPIV, 1, [ 'none' ], new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Complex128Array( [ 1, 0, 1, 0, 1, 0, 1, 0 ] ), 4, new Complex128Array( 4 ), 4, new Float64Array( 1 ), new Float64Array( 1 ), 1, new Float64Array( 1 ), 1, null, null ); // eslint-disable-line max-len
	assert.equal( info, 0 );
	assert.deepEqual( Array.from( reinterpret( AFB, 0 ) ), tc.afb, 'afb' );
	info = zgbsvx( 'column-major', 'factored', 'no-transpose', 4, 1, 1, 1, AB, 3, AFB, 4, IPIV, 1, equed, new Float64Array( tc.r ), 1, new Float64Array( tc.c ), 1, new Complex128Array( tc.b ), 4, X, 4, rcond, FERR, 1, BERR, 1, null, null ); // eslint-disable-line max-len
	assert.equal( info, tc.info );
	assert.equal( info, -14 );
	assert.equal( equed[ 0 ], 'column' );
	assert.deepEqual( Array.from( reinterpret( X, 0 ) ), tc.x );
	assert.deepEqual( Array.from( FERR ), tc.ferr );
	assert.deepEqual( Array.from( BERR ), tc.berr );
	assert.equal( rcond[ 0 ], tc.rcond );
});
