/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import dpptrf from '../../dpptrf/lib/base.js';
import dppsvx from './../lib/dppsvx.js';


// FIXTURES //

import bad_scale_zero from './fixtures/bad_scale_zero.json' with { type: 'json' };


// TESTS //

test( 'dppsvx is a function', function t() {
	assert.strictEqual( typeof dppsvx, 'function', 'is a function' );
});

test( 'dppsvx has expected arity', function t() {
	assert.strictEqual( dppsvx.length, 21, 'has expected arity' );
});

test( 'dppsvx throws TypeError for invalid uplo', function t() {
	assert.throws( function throws() {
		dppsvx( 'column-major', 2, 'invalid', new Float64Array( 4 ), 2, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, TypeError );
});

test( 'dppsvx throws RangeError for negative N', function t() {
	assert.throws( function throws() {
		dppsvx( 'column-major', 'equilibrate', 'upper', -1, 2, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dppsvx throws RangeError for negative nrhs', function t() {
	assert.throws( function throws() {
		dppsvx( 'column-major', 'equilibrate', 'upper', new Float64Array( 4 ), -1, new Float64Array( 4 ), new Float64Array( 4 ), 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 2, new Float64Array( 4 ), 2, 2, new Float64Array( 4 ), 1, new Float64Array( 4 ), 1, new Float64Array( 4 ), new Float64Array( 4 ) );
	}, RangeError );
});

test( 'dppsvx returns the reference INFO (-8), not a throw, for a zero scale factor with fact = factored and equed = yes', function t() {
	const tc = bad_scale_zero;
	const AP = new Float64Array( [ 4.0, 2.0, 5.0, 1.0, 3.0, 6.0 ] );
	const AFP = new Float64Array( AP );
	const X = new Float64Array( [ -7.0, -7.0, -7.0 ] );
	const rcond = new Float64Array( [ -7.0 ] );
	const FERR = new Float64Array( [ -7.0 ] );
	const BERR = new Float64Array( [ -7.0 ] );
	const eq = [ 'yes' ];
	dpptrf( 'upper', 3, AFP, 1, 0 );
	const info = dppsvx( 'column-major', 'factored', 'upper', 3, 1, AP, AFP, eq, new Float64Array( [ 1.0, 0.0, 1.0 ] ), 1, new Float64Array( [ 7.0, 10.0, 10.0 ] ), 3, X, 3, rcond, FERR, 1, BERR, 1, null, null ); // eslint-disable-line max-len
	assert.strictEqual( info, tc.info, 'info' );
	assert.strictEqual( eq[ 0 ], 'yes', 'equed' );
	assert.strictEqual( rcond[ 0 ], tc.rcond, 'rcond' );
	assert.deepStrictEqual( Array.from( X ), tc.x, 'x' );
	assert.deepStrictEqual( Array.from( FERR ), tc.ferr, 'ferr' );
	assert.deepStrictEqual( Array.from( BERR ), tc.berr, 'berr' );
});
