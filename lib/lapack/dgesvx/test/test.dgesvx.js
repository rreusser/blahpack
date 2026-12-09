/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dgesvx from './../lib/dgesvx.js';
import bad_scale_both from './fixtures/bad_scale_both.json' with { type: 'json' };


// TESTS //

test( 'dgesvx is a function', function t() {
	assert.strictEqual( typeof dgesvx, 'function', 'is a function' );
});

test( 'dgesvx has expected arity', function t() {
	assert.strictEqual( dgesvx.length, 27, 'has expected arity' );
});

test( 'dgesvx throws TypeError for invalid trans', function t() {
	assert.throws( function throws() {
		const rcond = new Float64Array( 1 );
		dgesvx( 'column-major', 2, 'invalid', new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, 2, 2, 1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, rcond, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1 );
	}, TypeError );
});

test( 'dgesvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		const rcond = new Float64Array( 1 );
		dgesvx( 'column-major', 'equilibrate', 'no-transpose', -1, 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, 2, 2, 1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, rcond, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1 );
	}, RangeError );
});

test( 'dgesvx throws RangeError for negative nrhs', function t() {
	assert.throws( function throws() {
		const rcond = new Float64Array( 1 );
		dgesvx( 'column-major', 'equilibrate', 'no-transpose', new Float64Array( 4 ), -1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, 2, 2, 1, 2, 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, rcond, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1 );
	}, RangeError );
});

test( 'dgesvx returns INFO = -11 (does not throw) for FACT=factored with a row scale factor that is not positive', function t() {
	const rcond = new Float64Array( [ -7.0 ] );
	const equed = [ 'none' ];
	const IPIV = new Int32Array( 3 );
	const FERR = new Float64Array( [ -7.0 ] );
	const BERR = new Float64Array( [ -7.0 ] );
	const tc = bad_scale_both;
	const AF = new Float64Array( 9 );
	const X = new Float64Array( 3 );
	let info;
	dgesvx( 'column-major', 'not-factored', 'no-transpose', 3, 1, new Float64Array( [ 4.0, 1.0, 1.0, 1.0, 3.0, 1.0, 1.0, 1.0, 2.0 ] ), 3, AF, 3, IPIV, 1, equed, new Float64Array( 3 ), 1, new Float64Array( 3 ), 1, new Float64Array( [ 6.0, 5.0, 4.0 ] ), 3, X, 3, rcond, FERR, 1, BERR, 1 );
	X.fill( -7.0 );
	FERR[ 0 ] = -7.0;
	BERR[ 0 ] = -7.0;
	rcond[ 0 ] = -7.0;
	equed[ 0 ] = 'both';
	info = dgesvx( 'column-major', 'factored', 'no-transpose', 3, 1, new Float64Array( [ 4.0, 1.0, 1.0, 1.0, 3.0, 1.0, 1.0, 1.0, 2.0 ] ), 3, AF, 3, IPIV, 1, equed, new Float64Array( tc.r ), 1, new Float64Array( tc.c ), 1, new Float64Array( [ 1.0, 2.0, 3.0 ] ), 3, X, 3, rcond, FERR, 1, BERR, 1 );
	assert.equal( info, tc.info );
	assert.equal( equed[ 0 ], 'both' );
	assert.deepEqual( Array.from( X ), tc.x );
	assert.deepEqual( Array.from( FERR ), tc.ferr );
	assert.deepEqual( Array.from( BERR ), tc.berr );
	assert.equal( rcond[ 0 ], tc.rcond );
});
